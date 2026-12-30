"""GTF/GFF to Parquet conversion."""

from collections.abc import Callable
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyranges1 as pr

from ._gtf_reader import read_gtf_keep_repeats
from .schema import BASE_PRESET, SchemaPreset

#: Metadata key used to record the source annotation format.
METADATA_SOURCE_FORMAT = b"gxf2parquet.source_format"

#: Metadata key recording whether ``Start`` is stored ``0``- or ``1``-based. Files
#: without it (built before v0.2.0) are 1-based.
METADATA_COORDINATE_BASE = b"gxf2parquet.coordinate_base"


def detect_format(path: Path) -> str:
    """Detect the annotation format from a file's extension.

    Args:
        path: Path to the annotation file (may be gzipped).

    Returns:
        ``'gtf'`` or ``'gff3'``.

    Raises:
        ValueError: If the extension is not recognised.
    """
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[:-3]

    if name.endswith(".gtf"):
        return "gtf"
    if name.endswith(".gff3") or name.endswith(".gff"):
        return "gff3"

    raise ValueError(
        f"Cannot detect format from file name {path.name!r}. "
        "Expected a .gtf, .gff, or .gff3 file (with optional .gz)."
    )


def write_gxf_parquet(
    df: pd.DataFrame,
    parquet_path: str | Path,
    *,
    source_format: str | None = None,
    zero_based: bool = False,
    partition_cols: list[str] | None = None,
    compression: str = "zstd",
) -> None:
    """Write annotation rows to Parquet with the package's file-level metadata.

    Args:
        df: Rows with ``Start`` already in the base given by ``zero_based``.
        parquet_path: Output file, or directory if partitioned.
        source_format: Source annotation format (``'gtf'`` or ``'gff3'``), if known.
        zero_based: Whether ``Start`` is 0-based rather than 1-based.
        partition_cols: Columns to partition by (e.g., ["Chromosome", "Feature"]).
        compression: Compression codec ('zstd', 'snappy', 'gzip', 'none').
    """
    table = pa.Table.from_pandas(df, preserve_index=False)
    metadata = {
        **(table.schema.metadata or {}),
        METADATA_COORDINATE_BASE: b"0" if zero_based else b"1",
    }
    if source_format is not None:
        metadata[METADATA_SOURCE_FORMAT] = source_format.encode()
    table = table.replace_schema_metadata(metadata)
    codec = compression if compression != "none" else None

    if partition_cols:
        missing = [c for c in partition_cols if c not in df.columns]
        if missing:
            raise ValueError(f"Partition columns not found: {missing}")
        pq.write_to_dataset(
            table,
            root_path=str(parquet_path),
            partition_cols=partition_cols,
            compression=codec,
        )
    else:
        pq.write_table(table, str(parquet_path), compression=codec)


def _apply_preset(df: pd.DataFrame, preset: SchemaPreset) -> None:
    """Cast the preset's columns in place, skipping those that are absent."""
    for columns, dtype in (
        (preset.categorical_columns, "category"),
        (preset.int16_columns, "Int16"),
        (preset.int32_columns, "Int32"),
        (preset.int64_columns, "Int64"),
    ):
        for col in columns:
            if col in df.columns:
                df[col] = df[col].astype(dtype)


def _build(
    read: Callable[[], pd.DataFrame],
    parquet_path: str | Path,
    *,
    source_format: str,
    preset: SchemaPreset,
    partition_cols: list[str] | None,
    compression: str,
    zero_based: bool,
) -> None:
    """Shared implementation of gtf_to_parquet and gff_to_parquet."""
    # pyranges1 returns a DataFrame subclass with 0-based, half-open coordinates.
    # GTF/GFF are 1-based and closed, so End is already the same number.
    df = pd.DataFrame(read())
    if not zero_based:
        df["Start"] = df["Start"] + 1
    _apply_preset(df, preset)
    write_gxf_parquet(
        df,
        parquet_path,
        source_format=source_format,
        zero_based=zero_based,
        partition_cols=partition_cols,
        compression=compression,
    )


def gtf_to_parquet(
    gtf_path: str | Path,
    parquet_path: str | Path,
    *,
    preset: SchemaPreset = BASE_PRESET,
    partition_cols: list[str] | None = None,
    compression: str = "zstd",
    zero_based: bool = False,
) -> None:
    """Convert a GTF file to Parquet format.

    Args:
        gtf_path: Path to input GTF file (may be gzipped).
        parquet_path: Path for output Parquet file or directory (if partitioned).
        preset: Schema preset defining column dtypes. Defaults to BASE_PRESET.
        partition_cols: Columns to partition by (e.g., ["Chromosome", "Feature"]).
            If provided, output will be a directory with Hive-style partitioning.
        compression: Compression codec ('zstd', 'snappy', 'gzip', 'none').
        zero_based: Store 0-based, half-open coordinates, as expected by
            ``pyranges1.read_parquet``. The default is 1-based, as in GTF. The choice
            is recorded in the file, so this package reads both correctly.
    """
    _build(
        lambda: read_gtf_keep_repeats(gtf_path),
        parquet_path,
        source_format="gtf",
        preset=preset,
        partition_cols=partition_cols,
        compression=compression,
        zero_based=zero_based,
    )


def gff_to_parquet(
    gff_path: str | Path,
    parquet_path: str | Path,
    *,
    preset: SchemaPreset = BASE_PRESET,
    partition_cols: list[str] | None = None,
    compression: str = "zstd",
    zero_based: bool = False,
) -> None:
    """Convert a GFF3 file to Parquet format.

    Args:
        gff_path: Path to input GFF3 file (may be gzipped).
        parquet_path: Path for output Parquet file or directory (if partitioned).
        preset: Schema preset defining column dtypes. Defaults to BASE_PRESET.
        partition_cols: Columns to partition by (e.g., ["Chromosome", "Feature"]).
            If provided, output will be a directory with Hive-style partitioning.
        compression: Compression codec ('zstd', 'snappy', 'gzip', 'none').
        zero_based: Store 0-based, half-open coordinates, as expected by
            ``pyranges1.read_parquet``. The default is 1-based, as in GFF3. The choice
            is recorded in the file, so this package reads both correctly.
    """
    _build(
        lambda: pr.read_gff3(str(gff_path)),
        parquet_path,
        source_format="gff3",
        preset=preset,
        partition_cols=partition_cols,
        compression=compression,
        zero_based=zero_based,
    )
