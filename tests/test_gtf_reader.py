"""Tests for the temporary GTF reader. Delete together with _gtf_reader.py."""

import gzip
from pathlib import Path

import pandas as pd
import pyranges1 as pr
import pytest

from gxf2parquet import _gtf_reader, gtf_to_parquet, read_gxf_parquet
from gxf2parquet._gtf_reader import read_gtf_keep_repeats

DATA = Path(__file__).parent
HASH_GTF = DATA / "refseq.hash_in_value.gtf"

# Attribute columns that need different handling. Each file must read exactly as
# pyranges1's own parser reads it.
ATTRIBUTES = {
    "no repeats": ['gene_id "a"; level 2;', 'gene_id "b";'],
    "repeats not adjacent": ['tag "x"; gene_id "a"; tag "y"; tag "z";'],
    "second repeated attribute appears later": [
        'gene_id "a"; tag "x"; tag "y";',
        'gene_id "b"; tag "x"; tag "y"; ont "1"; ont "2";',
        'gene_id "c"; ont "3"; ont "4";',
    ],
    "no final semicolon": ['gene_id "a"; tag "x"; tag "y"', 'gene_id "b"; tag "x"'],
    "space after final semicolon": ['gene_id "a"; tag "x"; tag "y"; '],
    "semicolon inside a value": [
        'gene_id "a"; note "one; two";',
        'gene_id "b"; tag "x"; tag "y"; note "one; tag two";',
    ],
    "unquoted repeats": ['gene_id "a"; n 1; n 2;', 'gene_id "b"; n "1"; n 2;'],
    "empty values": ['gene_id "a"; tag ""; tag "";', 'gene_id ""; tag "x"; tag "";'],
    "similar names": [
        'gene_id "a"; tag "x"; tag "y";',
        'gene_id "b"; tag "x"; mytag "y"; tag2 "z"; tag "w";',
    ],
    "comment after a feature": [
        'gene_id "a"; tag "x"; tag "y"; # checked by "hand"',
        'gene_id "b"; level 2;# note "c";',
    ],
    "comma inside a repeat": ['gene_id "a"; tag "x,y"; tag "z";'],
}


def write_gtf(path: Path, attributes: list[str]) -> Path:
    core = "chr1\tsrc\tgene\t{}\t{}\t.\t+\t.\t"
    lines = [core.format(i, i + 9) + text for i, text in enumerate(attributes, 1)]
    # Comments may also appear between rows.
    path.write_text("\n".join(["#!header", lines[0], "# comment", *lines[1:]]) + "\n")
    return path


def assert_same_as_pyranges(path: Path) -> None:
    expected = pd.DataFrame(pr.read_gtf(path, duplicate_attr=True))
    actual = read_gtf_keep_repeats(path)
    # Missing values may be None or NaN with pandas 2.
    for df in (expected, actual):
        for column in [c for c in df if df[c].dtype.kind == "O"]:
            df[column] = df[column].where(df[column].notna(), "<missing>")
    pd.testing.assert_frame_equal(actual, expected)


@pytest.fixture
def no_fallback(monkeypatch):
    """Fail if the slow pyranges1 parser is used by the code under test."""
    original = pr.read_gtf

    def read_gtf(*args, **kwargs):
        assert not kwargs.get("duplicate_attr"), "fell back to the slow parser"
        return original(*args, **kwargs)

    monkeypatch.setattr(_gtf_reader.pr, "read_gtf", read_gtf)


class TestSameAsPyranges:
    @pytest.mark.parametrize("name", ATTRIBUTES)
    def test_attribute_styles(self, tmp_path, name):
        path = write_gtf(tmp_path / "in.gtf", ATTRIBUTES[name])
        assert_same_as_pyranges(path)

    def test_all_styles_across_chunks(self, tmp_path, monkeypatch):
        monkeypatch.setattr(_gtf_reader, "_CHUNK_ROWS", 3)
        rows = [text for texts in ATTRIBUTES.values() for text in texts]
        assert_same_as_pyranges(write_gtf(tmp_path / "in.gtf", rows))

    def test_gencode(self):
        assert_same_as_pyranges(DATA / "gencode.exampleduplicatetags.gtf")

    def test_gzipped(self, tmp_path):
        path = tmp_path / "in.gtf.gz"
        text = (DATA / "gencode.exampleduplicatetags.gtf").read_bytes()
        path.write_bytes(gzip.compress(text))
        assert_same_as_pyranges(path)

    def test_falls_back_if_rows_do_not_match(self, tmp_path):
        """A comment with nine columns looks like a row in the raw text."""
        path = tmp_path / "in.gtf"
        row = 'chr1\tsrc\tgene\t1\t10\t.\t+\t.\tgene_id "a"; tag "x"; tag "y";\n'
        path.write_text(row + "#" + row + row)
        assert_same_as_pyranges(path)


def test_fast_path_is_used(tmp_path, no_fallback):
    path = write_gtf(tmp_path / "in.gtf", ATTRIBUTES["repeats not adjacent"])
    assert read_gtf_keep_repeats(path)["tag"].tolist() == ["x,y,z"]


def test_hash_inside_a_value_keeps_the_row(tmp_path, no_fallback):
    """Real RefSeq rows, which pyranges1 cuts short at the '#'."""
    path = tmp_path / "out.parquet"
    gtf_to_parquet(HASH_GTF, path)
    df = read_gxf_parquet(path, as_pyranges=False).set_index("gene_id")
    synonyms = df.loc[df["Feature"] == "gene", "gene_synonym"]
    assert synonyms["TEX46"] == "C1orf234,TEX#"
    assert synonyms["GRPEL1"] == "GrpE,HMGE,mt-GrpE#1"
    assert synonyms["GRPEL2"] == "Mt-GrpE#2"
    assert synonyms["SDR16C5"] == "EPHD-2,RDH#2,RDH-E2,RDHE2,retSDR2"


def test_hash_inside_a_value_and_a_comment(tmp_path, no_fallback):
    rows = ['gene_id "a"; note "b #1"; level 2; # by hand "too"']
    df = read_gtf_keep_repeats(write_gtf(tmp_path / "in.gtf", rows))
    assert df.iloc[0, 8:].to_dict() == {"gene_id": "a", "note": "b #1", "level": "2"}


def test_attributes_only_present_after_a_hash(tmp_path):
    rows = ['gene_id "a"; note "b #1"; level 2;', 'gene_id "b";']
    df = read_gtf_keep_repeats(write_gtf(tmp_path / "in.gtf", rows))
    assert df["note"].iloc[0] == "b #1"
    assert df["level"].iloc[0] == "2"
    assert df.loc[1, ["note", "level"]].isna().all()
