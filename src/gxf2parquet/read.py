"""Parquet reading utilities."""

from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import pyranges1 as pr

from .convert import METADATA_COORDINATE_BASE, METADATA_SOURCE_FORMAT


def _read_file_metadata(parquet_path: str | Path) -> dict[bytes, bytes]:
    """Read the schema metadata of a Parquet file or partitioned dataset."""
    return pq.ParquetDataset(str(parquet_path)).schema.metadata or {}


def is_zero_based(parquet_path: str | Path) -> bool:
    """Whether ``Start`` is stored 0-based. Files without the metadata are 1-based."""
    return _read_file_metadata(parquet_path).get(METADATA_COORDINATE_BASE) == b"0"


def _shift_start_filters(filters: list) -> list:
    """Translate 1-based ``Start`` filter values for a file stored 0-based."""
    shifted = []
    for item in filters:
        if isinstance(item, list):
            shifted.append(_shift_start_filters(item))
            continue
        column, operator, value = item
        if column == "Start":
            if isinstance(value, (list, tuple, set)):
                value = [v - 1 for v in value]
            else:
                value = value - 1
        shifted.append((column, operator, value))
    return shifted


def read_source_format(parquet_path: str | Path) -> str | None:
    """Read the source format from Parquet file-level metadata.

    Returns the value of the ``gxf2parquet.source_format`` key (e.g. ``"gtf"``
    or ``"gff3"``), or ``None`` if the key is absent (e.g. files built before
    this metadata was added).

    Args:
        parquet_path: Path to a Parquet file or partitioned dataset directory.

    Returns:
        Source format string, or ``None`` if metadata key is not present.
    """
    raw = _read_file_metadata(parquet_path).get(METADATA_SOURCE_FORMAT)
    return None if raw is None else raw.decode()


def read_gxf_parquet(
    parquet_path: str | Path,
    *,
    columns: list[str] | None = None,
    filters: list[tuple] | list[list[tuple]] | None = None,
    as_pyranges: bool = True,
) -> pr.PyRanges | pd.DataFrame:
    """Read a GXF (GTF/GFF) Parquet file into a PyRanges object or pandas DataFrame.

    Args:
        parquet_path: Path to Parquet file or partitioned dataset directory.
        columns: List of columns to read. If None, reads all columns.
        filters: Row group filters for predicate pushdown.
            Can be a list of tuples like [("Chromosome", "==", "chr1")]
            or a list of lists for OR conditions. ``Start`` values are always
            1-based, however the file stores them.
        as_pyranges: If True (default), returns a PyRanges object with 0-based coordinates.
            If False, returns a pandas DataFrame with 1-based coordinates.

    Returns:
        PyRanges object (if as_pyranges=True) or pandas DataFrame (if as_pyranges=False).

    Examples:
        # Read as PyRanges (default)
        gr = read_gxf_parquet("annotations.parquet")

        # Read as DataFrame with 1-based coordinates
        df = read_gxf_parquet("annotations.parquet", as_pyranges=False)

        # Read specific columns
        gr = read_gxf_parquet("annotations.parquet", columns=["Chromosome", "Start", "End", "gene_name"])

        # Read with filters (predicate pushdown)
        gr = read_gxf_parquet(
            "annotations.parquet",
            filters=[("Chromosome", "==", "chr1"), ("Feature", "==", "gene")]
        )
    """
    zero_based = is_zero_based(parquet_path)
    if filters and zero_based:
        filters = _shift_start_filters(filters)

    df = pq.read_table(str(parquet_path), columns=columns, filters=filters).to_pandas()

    # Stored base -> requested base: PyRanges are 0-based, DataFrames 1-based.
    shift = int(zero_based) - int(as_pyranges)
    if shift and "Start" in df.columns:
        df["Start"] = df["Start"] + shift

    return pr.PyRanges(df) if as_pyranges else df
