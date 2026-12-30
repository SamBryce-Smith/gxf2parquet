"""TEMPORARY: read a GTF, keeping repeated attributes, faster than pyranges1 can.

``pr.read_gtf(duplicate_attr=True)`` parses attributes in pure Python. Its default
parser is compiled, but keeps only the last value of a repeated attribute such as
``tag``. This module uses the compiled parser and then repairs the rows it got wrong
from the raw text. It also restores the attributes that pyranges1 drops from rows with
a ``#`` inside a quoted value.

Delete this module and call ``pr.read_gtf(path, duplicate_attr=True)`` instead once
gtfreader has fixed both. ``tests/test_upstream_triggers.py`` fails when that happens;
see "Temporary code" in ``docs/RELEASING.md``.
"""

import re
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pacsv
import pyranges1 as pr
from gtfreader import parse_kv_fields

_GTF_COLUMNS = [
    "Chromosome",
    "Source",
    "Feature",
    "Start",
    "End",
    "Score",
    "Strand",
    "Frame",
    "Attribute",
]

# Text up to a comment. GTF allows comments after a feature, so a "#" only belongs to a
# value if it is inside quotes.
_BEFORE_COMMENT = re.compile(r'(?:[^"#]|"[^"]*(?:"|$))*')

# Rows repaired at a time, which limits how much text is held as Python strings.
_CHUNK_ROWS = 100_000


def read_gtf_keep_repeats(path: str | Path) -> pd.DataFrame:
    """Read a GTF with 0-based ``Start`` and repeated attributes joined by commas.

    Same result as ``pr.read_gtf(path, duplicate_attr=True)``, except that rows with a
    ``#`` inside a quoted value are complete.
    """
    df = pd.DataFrame(pr.read_gtf(str(path)))
    raw = _read_raw_attributes(path, df)
    if raw is None:
        return pd.DataFrame(pr.read_gtf(str(path), duplicate_attr=True))
    return _repair_attributes(df, raw)


def _read_raw_attributes(path: str | Path, df: pd.DataFrame) -> pa.ChunkedArray | None:
    """Read the attribute text, or return None if it cannot be matched to ``df``."""
    try:
        table = pacsv.read_csv(
            str(path),
            read_options=pacsv.ReadOptions(column_names=_GTF_COLUMNS),
            parse_options=pacsv.ParseOptions(
                delimiter="\t",
                quote_char=False,
                invalid_row_handler=lambda row: (
                    "skip" if row.text.lstrip().startswith("#") else "error"
                ),
            ),
            convert_options=pacsv.ConvertOptions(
                include_columns=["Start", "Attribute"],
                column_types={"Start": pa.int64(), "Attribute": pa.string()},
            ),
        )
    except pa.ArrowInvalid:
        return None
    if not np.array_equal(table["Start"].to_numpy() - 1, df["Start"].to_numpy()):
        return None
    return table["Attribute"]


def _repair_attributes(df: pd.DataFrame, raw: pa.ChunkedArray) -> pd.DataFrame:
    """Correct the attribute columns of ``df`` from the raw text."""
    has_hash = pc.match_substring(raw, "#").to_numpy()

    # A row can only repeat an attribute if its text holds more attributes than it has
    # values. Semicolons give an upper limit; the last one may be missing.
    unterminated = pc.invert(pc.ends_with(pc.utf8_rtrim_whitespace(raw), ";"))
    surplus = pc.count_substring(raw, ";").to_numpy() + unterminated.to_numpy()
    for column in df.columns.difference(_GTF_COLUMNS):
        surplus = surplus - df[column].notna().to_numpy()

    # Column name -> (row numbers, new values)
    changes: dict[str, tuple[list[int], list]] = {}
    shared: dict[str, str] = {}

    def change(column: str, row: int, value) -> None:
        rows, values = changes.setdefault(column, ([], []))
        rows.append(row)
        values.append(value)

    def change_repeats(row: int, attributes: dict[str, list[str]]) -> None:
        for key, values in attributes.items():
            if len(values) > 1:
                joined = ",".join(values)
                change(key, row, shared.setdefault(joined, joined))

    # Searching for the attributes known to repeat is faster than parsing the row.
    repeating: list[str] = []
    find_repeating = None

    to_check = np.flatnonzero((surplus > 0) | has_hash)
    for start in range(0, len(to_check), _CHUNK_ROWS):
        rows = to_check[start : start + _CHUNK_ROWS]
        texts = raw.take(pa.array(rows)).to_pylist()
        for row, text in zip(rows.tolist(), texts, strict=True):
            if find_repeating is not None and not has_hash[row]:
                attributes = _group(find_repeating(text))
                n_repeats = sum(map(len, attributes.values())) - len(attributes)
                if n_repeats == surplus[row]:
                    change_repeats(row, attributes)
                    continue

            # Not fully explained by known repeats, so parse the whole row.
            if has_hash[row]:
                text = _BEFORE_COMMENT.match(text).group()
            attributes = _group(parse_kv_fields(text))
            if has_hash[row]:
                for key in {*df.columns.difference(_GTF_COLUMNS), *attributes}:
                    values = attributes.get(key)
                    change(key, row, np.nan if values is None else ",".join(values))
                continue
            change_repeats(row, attributes)
            new = [
                k for k, v in attributes.items() if len(v) > 1 and k not in repeating
            ]
            if new:
                repeating += new
                keys = "|".join(map(re.escape, repeating))
                find_repeating = re.compile(rf'(?:^|;)\s*({keys})\s+"([^"]*)"').findall

    for column, (rows, values) in changes.items():
        if column in df.columns:
            dtype = df[column].dtype
            updated = df[column].to_numpy(dtype=object, copy=True)
        else:
            dtype = None
            updated = np.full(len(df), np.nan, dtype=object)
        updated[rows] = values
        df[column] = pd.Series(updated, index=df.index, dtype=dtype)
    return df


def _group(pairs: list[tuple[str, str]]) -> dict[str, list[str]]:
    """Collect the values of each attribute, in order."""
    grouped: dict[str, list[str]] = {}
    for key, value in pairs:
        grouped.setdefault(key, []).append(value)
    return grouped
