# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is a GTF to Parquet conversion utility for genomics workflows. It converts GTF (Gene Transfer Format) annotation files to Apache Parquet format to enable:
- One-time parsing with persistent column structure
- Predicate pushdown for efficient filtered reads
- Columnar storage with compression
- Explicit schema with optimized dtypes (categoricals)

## Quick Reference

```
src/gxf2parquet/
├── __init__.py       # Public API exports
├── convert.py        # gtf_to_parquet(), gff_to_parquet(), write_gxf_parquet()
├── read.py           # read_gxf_parquet(), file metadata, coordinate conversion
├── _gtf_reader.py    # TEMPORARY faster GTF reader; see docs/RELEASING.md
├── query.py          # query_gxf_parquet(): regions/strand/filters on top of read.py
├── filters.py        # Region, strand and --filter parsing
├── schema.py         # BASE_PRESET, GENCODE_PRESET, ENSEMBL_PRESET, get_preset()
├── write.py          # Output format detection, core columns, text output
└── cli.py            # CLI entry point: gxf2parquet

tests/                # pytest suite
benchmarks/           # GNU time harness (pixi), see benchmarks/README.md
```

## API Reference

### `gtf_to_parquet()` / `gff_to_parquet()` (src/gxf2parquet/convert.py)

```python
def gtf_to_parquet(
    gtf_path: str | Path,
    parquet_path: str | Path,
    *,
    preset: SchemaPreset = BASE_PRESET,       # The CLI defaults to gencode instead
    partition_cols: list[str] | None = None,  # e.g., ["Chromosome", "Feature"]
    compression: str = "zstd",                # Options: "zstd", "snappy", "gzip", "none"
    zero_based: bool = False,                 # True: 0-based, for pr.read_parquet
) -> None
```

Converts a GTF file to Parquet format with optional partitioning.

### `read_gxf_parquet()` (src/gxf2parquet/read.py)

```python
def read_gxf_parquet(
    parquet_path: str | Path,
    *,
    columns: list[str] | None = None,
    filters: list[tuple] | list[list[tuple]] | None = None,
    as_pyranges: bool = True,  # False returns DataFrame with 1-based coords
) -> pr.PyRanges | pd.DataFrame
```

Reads a GTF Parquet file as a PyRanges object or pandas DataFrame. PyRanges are always 0-based; DataFrames and `Start` filter values are always 1-based, whichever base the file uses.

## Build & Development Commands

```bash
# Install in development mode
uv sync

# Install without dev dependencies
uv sync --no-dev

# Run all tests
uv run pytest

# Run specific test
uv run pytest tests/test_convert.py::TestRoundtrip::test_roundtrip

# Run benchmarks (Linux, needs pixi; run from benchmarks/)
pixi run bench --label "what changed"
```

## Pre-commit Hooks

```bash
# Install pre-commit hooks (after uv sync)
uv run prek install

# Run hooks manually on all files
uv run prek run --all-files
```

## Schema Presets

### GENCODE_PRESET

**Categorical columns:** Chromosome, Source, Feature, Strand, Score, Frame, gene_type, transcript_type, level, transcript_support_level
**Integer columns:** exon_number
**Use for:** GENCODE annotation files

### ENSEMBL_PRESET

**Categorical columns:** Chromosome, Source, Feature, Strand, Score, Frame, gene_biotype, transcript_biotype, gene_source, transcript_source, transcript_support_level
**Integer columns:** exon_number, gene_version, transcript_version, exon_version
**Use for:** Ensembl annotation files

### Usage in code

```python
from gxf2parquet import GENCODE_PRESET, ENSEMBL_PRESET, get_preset

# Direct import
gtf_to_parquet("file.gtf", "file.parquet", preset=GENCODE_PRESET)

# Or by name
preset = get_preset("ensembl")
gtf_to_parquet("file.gtf", "file.parquet", preset=preset)
```

## Coordinate System

The package stores GTF-native coordinates (1-based, closed intervals) in the Parquet file by default. `zero_based=True` / `--zero-based` stores 0-based coordinates instead. The base is recorded in the file metadata (`gxf2parquet.coordinate_base`); files without the key are 1-based.

```python
# Stored in Parquet: GTF-native 1-based coordinates
# Row in file: Start=1001, End=2000

# Reading as PyRanges (default, as_pyranges=True)
gr = read_gxf_parquet("file.parquet")
gr.Start  # 1000 (converted to 0-based)
gr.End  # 2000 (unchanged, half-open end)

# Reading as DataFrame (as_pyranges=False)
df = read_gxf_parquet("file.parquet", as_pyranges=False)
df["Start"]  # 1001 (1-based, as stored)
df["End"]  # 2000 (1-based, as stored)
```

**Key conversion (pyranges to GTF):**
```python
parquet_start = pyranges_start + 1  # pyranges is 0-based
parquet_end = pyranges_end  # already correct (half-open end equals closed end)
```

## Common Query Patterns

```python
from gxf2parquet import read_gxf_parquet

# Filter by chromosome and feature type (predicate pushdown)
gr = read_gxf_parquet(
    "annotations.parquet",
    filters=[("Chromosome", "==", "chr1"), ("Feature", "==", "gene")],
)

# Load only specific columns
gr = read_gxf_parquet(
    "annotations.parquet",
    columns=["Chromosome", "Start", "End", "gene_name", "gene_type"],
)

# Get raw DataFrame for non-interval analysis
df = read_gxf_parquet("annotations.parquet", as_pyranges=False)

# Combine filters and column selection
gr = read_gxf_parquet(
    "annotations.parquet",
    columns=["Chromosome", "Start", "End", "gene_name"],
    filters=[("Chromosome", "in", ["chr1", "chr2"]), ("Feature", "==", "exon")],
)
```

## Key Design Decisions

- **Partitioning**: Off by default; `Chromosome` and `Feature` suit common query patterns
- **Coordinates**: Store GTF-native coordinates (1-based, closed intervals), not pyranges coordinates (0-based, half-open)
- **Categoricals**: Columns like Chromosome, Source, Feature, Strand, gene_type, transcript_type are stored as categoricals
- **Multi-value attributes**: Repeated attributes such as `tag` and `ont` are stored as one comma-joined string, so equality filters do not match a single tag
- **Threads**: The CLI calls `pr.set_num_threads` (default 1), which sizes pyarrow's pools for the whole process. Library functions never change it

## Dependencies

- `pyranges1>=1.5.3` - GTF/GFF3 parsing and writing
- `gtfreader>=0.3.1` - Attribute parsing; also used by pyranges1
- `pandas` - DataFrame handling (2.x and 3.x)
- `pyarrow>=25.0.1` - Parquet read/write. Older versions can hang at exit after a partitioned write (apache/arrow GH-49942)

## pyranges1 vs pyranges & accessing pyranges1 documentation

**Important:** pyranges1 has significant structural differences from the original pyranges and has renamed many methods. Always consult the official documentation rather than relying on training data.

### Accessing Documentation

Get a primer prompt for pyranges1 tasks:
```python
import pyranges1 as pr

pr.assistant.prompt()
```

Export complete pyranges1 documentation as a reference file:
```python
pr.assistant.export_docs("pr_docs.txt")
```

## CLI Reference

See README.md for comprehensive CLI usage examples. The CLI command is `gxf2parquet`.

### `query` output formats

The `query` subcommand selects its output format via `-of` / `--output-format`
(choices: `gtf`, `gff3`, `bed`, `tsv`, `csv`, `parquet`). When omitted, the format is
inferred from the `--output` file extension, then the source format stored in the Parquet
metadata, falling back to `gtf`.

- **gtf / gff3 / bed**: the core columns are **always** included regardless of `--columns`.
  Core columns passed to `--columns` are silently ignored (deduplicated), so `--columns`
  effectively filters attribute/optional columns only. BED keeps any non-standard columns
  as extra fields past the standard 6. The core sets live in
  `src/gxf2parquet/write.py` as `CORE_GXF_COLUMNS` and `CORE_BED_COLUMNS`.
- **tsv / csv**: honour `--columns` verbatim and always emit a header row. Coordinates are
  1-based (as stored) by default; `--xsv-zero-based` switches to BED-like 0-based Start
  (the flag is ignored, with a warning, for other formats).
- **parquet**: honours `--columns` verbatim; warns if core GTF columns are missing (the
  file will not be convertible back to valid GTF/GFF3).
