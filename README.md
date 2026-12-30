# gxf2parquet

Parse and transform Gene Transfer Format (GTF) annotation files to Apache Parquet format for more efficient and powerful downstream analysis.

## Contents

- [Motivation](#motivation)
- [Features](#features)
- [Installation](#installation)
- [Quick Start](#quick-start)
  - [CLI Usage](#cli-usage)
  - [Python API](#python-api)
- [Schema Presets](#schema-presets)
- [Coordinate System](#coordinate-system)
- [Benchmarks](#benchmarks)
- [Developer Guide](#developer-guide)
  - [Setting Up](#setting-up)
  - [Pre-commit Hooks](#pre-commit-hooks)
  - [Testing](#testing)
  - [Benchmarking](#benchmarking)
- [License](#license)

---

## Motivation

I heavily use the pyranges1 library during my day-to-day analysis when working with transcriptome annotations and intervals. Loading a full GTF file into memory is fairly time intensive (~ 1 min), mainly due to the requirement to perform complex parsing of the attribute field to extract key-value pairs, which is inconvenient in interactive/exploratory analysis. I also regularly find myself only needing a subset of the intervals and metadata for analysis (e.g. exon intervals, protein coding genes), which is currently only possible by first reading and parsing the complete GTF file into a pyranges object (pandas dataframe) into memory before subsetting.

[↑ Back to contents](#contents)

---

## Features

- **One-time parsing**: Parse the key-value pairs from the GTF attribute field into individual columns once for a given reference file, speedily read Parquet many times
- **Load what you need**: Leverage predicate pushdown to pre-filter for intervals of interest (e.g. chromosome, strand, exon/CDS entries etc.) and load only the columns (e.g. attribute keys) you need for analysis
- **Optimized dtypes**: Efficiently encode datatypes, reducing in-memory object size and avoiding per-run inference
- **Compatible with pyranges1**: Returns pyranges1 objects by default for downstream analysis, relying on the same core dependencies (pandas, pyarrow)
- **Reduced disk space usage with Parquet vs uncompressed/gzipped TSV**

[↑ Back to contents](#contents)

---

## Installation

Requires Python 3.12+.

```bash
uv pip install gxf2parquet
```

[↑ Back to contents](#contents)

---

## Quick Start

### CLI Usage

```bash
# Build: convert GENCODE GTF to Parquet (default gencode preset)
gxf2parquet build gencode.v47.annotation.gtf.gz gencode.parquet

# Build: partition by Chromosome and Feature for faster region/feature queries
gxf2parquet build gencode.v47.annotation.gtf.gz gencode.parquet \
    --partition-cols Chromosome Feature

# Build: Ensembl GTF with matching preset
gxf2parquet build Homo_sapiens.GRCh38.113.gtf.gz ensembl.parquet --preset ensembl

# Build: GFF3 input (auto-detected from extension), snappy compression
gxf2parquet build Homo_sapiens.GRCh38.113.gff3.gz ensembl.parquet \
    --preset ensembl --compression snappy

# Query: all genes on chr1, written as GTF to stdout
gxf2parquet query gencode.parquet --region chr1 --filter Feature eq gene

# Query: region with strand filter, keep a couple of attribute columns, write to GTF file.
# For gtf/gff3/bed output the core columns are ALWAYS included; --columns filters
# attribute/optional columns only (core columns listed here are ignored).
# Only intervals fully contained within the region are returned.
# Coordinates are assumed to follow GFF/GTF convention
gxf2parquet query gencode.parquet \
    --region chr1:11869-14409 --strand plus \
    --columns gene_name transcript_id \
    --output chr1_region.gtf

# Query: BED output — standard 6 columns plus gene_name as an extra field
gxf2parquet query gencode.parquet \
    --region chr1:11869-14409 --strand plus \
    --columns gene_name --output chr1_region.bed

# Query: TSV output with a header row (e.g. a tx2gene table).
# Coordinates are 1-based as stored; add --xsv-zero-based for BED-like 0-based Start.
gxf2parquet query gencode.parquet \
    --filter Feature eq transcript \
    --columns transcript_id gene_id gene_name -of tsv \
    --output tx2gene.tsv

# Query: region selecting non-standard columns — write to Parquet (breaks the GTF layout)
gxf2parquet query gencode.parquet \
    --region chr1:11869-14409 --strand plus \
    --columns Chromosome Start End Strand Feature gene_name \
    --output chr1_region.parquet

# Query: filter by feature set and gene type, save as Parquet for downstream use
gxf2parquet query gencode.parquet \
    --filter Feature isin exon,CDS \
    --filter gene_type eq protein_coding \
    --output coding_exons.parquet

# Query: whole chromosome, GFF3 output
gxf2parquet query gencode.parquet --region chr2 --output chr2.gff3
```

### Python API

```python
from gxf2parquet import gtf_to_parquet, read_gxf_parquet, GENCODE_PRESET

# Convert GTF to Parquet (partitioned for efficient filtered reads)
gtf_to_parquet(
    "gencode.v47.annotation.gtf.gz",
    "gencode.parquet",
    preset=GENCODE_PRESET,
    partition_cols=["Chromosome", "Feature"],
)

# Read as PyRanges object (default, 0-based coordinates) with predicate pushdown
gr = read_gxf_parquet(
    "gencode.parquet",
    columns=["Chromosome", "Start", "End", "gene_name", "gene_type"],
    filters=[("Chromosome", "==", "chr1"), ("Feature", "==", "gene")],
)

# Region query with strand — combines coordinate range and column filters
gr = read_gxf_parquet(
    "gencode.parquet",
    columns=["Chromosome", "Start", "End", "Strand", "Feature", "gene_name"],
    filters=[
        ("Chromosome", "==", "chr1"),
        ("Start", ">=", 11869),
        ("End", "<=", 14409),
        ("Strand", "==", "+"),
    ],
)

# Read as pandas DataFrame with 1-based coordinates
df = read_gxf_parquet("gencode.parquet", as_pyranges=False)
```

### Threads

The CLI uses **one thread by default**. Pass `-t` / `--threads` to `build` or `query` to use more:

```bash
gxf2parquet build gencode.v47.annotation.gtf.gz gencode.parquet --threads 4
```

Do not expect much from it: on a 466,000-row GENCODE subset, 4 threads were no faster than 1 beyond the variation between runs. Threads help with splitting the text file into columns and with reading and writing Parquet, but `build` spends most of its time parsing the attribute column, which always uses one thread.

The Python functions leave the thread count alone, so pyarrow uses every core unless you limit it for the whole process:

```python
import pyranges1 as pr

pr.set_num_threads(1)
```

[↑ Back to contents](#contents)

---

## Schema Presets

Two presets are available for common GTF sources:

- **GENCODE_PRESET**: Categorical columns for `gene_type`, `transcript_type`
- **ENSEMBL_PRESET**: Categorical columns for `gene_biotype`, `transcript_biotype`

[↑ Back to contents](#contents)

---

## Known limitations

- **GFF3 values containing `#`:** the rest of that row's attributes are lost, because pyranges1 treats `#` as the start of a comment. In the human RefSeq GFF3 this affects 8,448 rows, mostly enhancers and silencers. GENCODE and Ensembl have none, and GTF files are not affected.

## Coordinate System

By default the package stores GTF-native coordinates (1-based, closed intervals) in the Parquet file.

When reading with `read_gxf_parquet()`:
- **Default behavior** (`as_pyranges=True`): Returns a PyRanges object with 0-based, half-open coordinates (Start coordinate is automatically converted by subtracting 1)
- **DataFrame mode** (`as_pyranges=False`): Returns a pandas DataFrame with 1-based coordinates
- **Filters** on `Start` are always 1-based

This ensures compatibility with both the GTF standard and PyRanges conventions.

### Reading files directly with pyranges1

`pyranges1.read_parquet()` expects 0-based coordinates, so it would misplace every `Start` in a default file by one base. To use it, build the file with `--zero-based` (or `zero_based=True` in Python):

```bash
gxf2parquet build gencode.v47.annotation.gtf.gz gencode.parquet --zero-based
```

The choice is recorded in the file, so `gxf2parquet` returns the same results for both kinds.

[↑ Back to contents](#contents)

---

## Benchmarks

On a 466,000-row GENCODE subset, attribute and region queries take about 1-3 s, compared with 15-17 s for plain pyranges1 reading the GTF each time. For a single small region, tabix is much faster still (about 0.01 s), but it cannot filter by attributes such as gene type or gene ID.

See [benchmarks/README.md](benchmarks/README.md) for the method and how to run it, and [benchmarks/results/summary.tsv](benchmarks/results/summary.tsv) for the results.

[↑ Back to contents](#contents)

---

## Developer Guide

### Setting Up

Requires Python 3.12+ and [uv](https://docs.astral.sh/uv/).

From the repository root, sync the project environment (includes dev dependencies by default):

```bash
uv sync
```

To install without dev dependencies:

```bash
uv sync --no-dev
```

### Pre-commit Hooks

The project uses [prek](https://prek.j178.dev/) for pre-commit hooks. To enable automatic checks on every commit:

```bash
# Install the git hooks
uv run prek install

# Run hooks manually on all files (optional)
uv run prek run --all-files
```

The configured hooks will automatically run before each commit to:
- Validate TOML file syntax
- Detect accidentally committed private keys
- Ensure executable scripts have proper shebangs
- Run ruff for linting and python code formatting

### Testing

```bash
# Run all tests
uv run pytest

# Run with verbose output
uv run pytest -v

# Run a specific test
uv run pytest tests/test_convert.py::TestRoundtrip::test_roundtrip
```

### Benchmarking

Requires Linux and [pixi](https://pixi.sh). From `benchmarks/`:

```bash
pixi run bench --label "what changed"
```

See [benchmarks/README.md](benchmarks/README.md) for the data, scenarios and options.

[↑ Back to contents](#contents)

---

## License

MIT
