"""Known problems in our dependencies. These tests FAIL once a problem is fixed.

Each test describes the behaviour we want and is expected to fail. If one passes, pytest
reports ``XPASS(strict)``: follow the steps under "Temporary code" in docs/RELEASING.md.
"""

import gtfreader.readers
import pyranges1 as pr
import pytest

CORE = "chr1\tsrc\tgene\t1\t10\t.\t+\t.\t"


@pytest.mark.xfail(
    strict=True,
    raises=AssertionError,
    reason="Trigger 1: gtfreader parses repeated attributes in pure Python",
)
def test_repeated_attributes_use_the_compiled_parser(tmp_path, monkeypatch):
    calls = []
    slow_parser = gtfreader.readers.to_rows_keep_duplicates

    def spy(*args, **kwargs):
        calls.append(args)
        return slow_parser(*args, **kwargs)

    monkeypatch.setattr(gtfreader.readers, "to_rows_keep_duplicates", spy)
    path = tmp_path / "in.gtf"
    path.write_text(CORE + 'gene_id "a"; tag "x"; tag "y";\n')
    if pr.read_gtf(path, duplicate_attr=True)["tag"].tolist() != ["x,y"]:
        pytest.fail("read_gtf no longer joins repeated attributes with commas")
    assert not calls


@pytest.mark.xfail(
    strict=True,
    raises=(AssertionError, KeyError),
    reason="Trigger 2: gtfreader cuts GTF rows at a '#' inside a value",
)
def test_gtf_hash_inside_a_value(tmp_path):
    path = tmp_path / "in.gtf"
    path.write_text(CORE + 'gene_id "a"; note "b #1"; gene_name "c"; # d\n')
    gr = pr.read_gtf(path, duplicate_attr=True)
    assert gr["note"].tolist() == ["b #1"]
    assert gr["gene_name"].tolist() == ["c"]
    assert "#" not in gr.columns


@pytest.mark.xfail(
    strict=True,
    raises=(AssertionError, KeyError),
    reason="Trigger 3: pyranges1 cuts GFF3 rows at a '#' inside a value",
)
def test_gff3_hash_inside_a_value(tmp_path):
    path = tmp_path / "in.gff3"
    path.write_text(CORE + "ID=a;note=b #1;gene_name=c\n")
    gr = pr.read_gff3(path)
    assert gr["note"].tolist() == ["b #1"]
    assert gr["gene_name"].tolist() == ["c"]
