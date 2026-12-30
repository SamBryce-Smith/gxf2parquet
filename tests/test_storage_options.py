"""Tests for coordinate base, threads, gzip output and partitioned metadata."""

import gzip
from importlib.metadata import version
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyranges1 as pr
import pytest

from gxf2parquet import (
    GENCODE_PRESET,
    gff_to_parquet,
    gtf_to_parquet,
    query_gxf_parquet,
    read_gxf_parquet,
    read_source_format,
)
from gxf2parquet.cli import main

DATA = Path(__file__).parent
GTF = DATA / "gencode.exampleduplicatetags.gtf"
GFF3 = DATA / "pyranges_data.gencode.gff.gz"


@pytest.fixture(params=[None, ["Chromosome", "Feature"]], ids=["file", "partitioned"])
def both_bases(request, tmp_path):
    """The same GTF stored 1-based and 0-based."""
    paths = []
    for zero_based in (False, True):
        path = tmp_path / f"zero_based_{zero_based}"
        gtf_to_parquet(
            GTF,
            path,
            preset=GENCODE_PRESET,
            partition_cols=request.param,
            zero_based=zero_based,
        )
        paths.append(path)
    return paths


class TestZeroBased:
    def test_stored_values_differ_by_one(self, tmp_path):
        one, zero = tmp_path / "one.parquet", tmp_path / "zero.parquet"
        gtf_to_parquet(GTF, one)
        gtf_to_parquet(GTF, zero, zero_based=True)
        starts = [pq.read_table(p, columns=["Start"]).to_pandas() for p in (one, zero)]
        assert (starts[0] - 1).equals(starts[1])

    def test_pyranges_reads_file_directly(self, tmp_path):
        path = tmp_path / "zero.parquet"
        gtf_to_parquet(GTF, path, zero_based=True)
        expected = pr.read_gtf(GTF, duplicate_attr=True)
        for column in ("Start", "End"):
            assert list(pr.read_parquet(path)[column]) == list(expected[column])

    @pytest.mark.parametrize("as_pyranges", [True, False])
    def test_reads_are_independent_of_base(self, both_bases, as_pyranges):
        one, zero = (read_gxf_parquet(p, as_pyranges=as_pyranges) for p in both_bases)
        pd.testing.assert_frame_equal(pd.DataFrame(one), pd.DataFrame(zero))

    def test_queries_are_independent_of_base(self, both_bases):
        start = sorted(read_gxf_parquet(both_bases[0], as_pyranges=False)["Start"])[5]
        queries = [
            # The first base of a feature: off-by-one errors change these results.
            {"regions": [f"chr1:{start}-100000000"]},
            {"regions": [f"chr1:{start}-100000000", "chr2"]},
            {"filters": [("Start", "==", start)]},
            {"filters": [("Start", "in", [start, 1])]},
            {"filters": [("End", ">", start), ("Feature", "==", "exon")]},
        ]
        for query in queries:
            one, zero = (
                query_gxf_parquet(p, as_pyranges=False, **query) for p in both_bases
            )
            assert len(one) > 0
            pd.testing.assert_frame_equal(one, zero)

    def test_columns_without_start(self, both_bases):
        for path in both_bases:
            df = read_gxf_parquet(path, columns=["gene_id"], as_pyranges=False)
            assert list(df.columns) == ["gene_id"]

    @pytest.mark.parametrize("flags", [[], ["--zero-based"]])
    def test_parquet_query_keeps_base_and_format(self, tmp_path, flags):
        source, subset = tmp_path / "in.parquet", tmp_path / "out.parquet"
        assert main(["build", str(GFF3), str(source), *flags]) == 0
        query = ["--filter", "Feature", "eq", "exon", "--output", str(subset)]
        assert main(["query", str(source), *query]) == 0
        pd.testing.assert_frame_equal(
            pq.read_table(subset).to_pandas(),
            pq.read_table(source, filters=[("Feature", "==", "exon")]).to_pandas(),
        )
        assert read_source_format(subset) == "gff3"
        expected = read_gxf_parquet(source, filters=[("Feature", "==", "exon")])
        pd.testing.assert_frame_equal(
            pd.DataFrame(read_gxf_parquet(subset)), pd.DataFrame(expected)
        )


def test_partitioned_source_format(tmp_path, capsys):
    """The stored format also decides the output of a partitioned dataset."""
    path = tmp_path / "partitioned"
    gff_to_parquet(GFF3, path, partition_cols=["Chromosome", "Feature"])
    assert read_source_format(path) == "gff3"
    assert main(["query", str(path), "--filter", "Feature", "eq", "gene"]) == 0
    assert capsys.readouterr().out.startswith("##gff-version 3\n")


class TestThreads:
    def test_default_is_one(self, tmp_path):
        pr.set_num_threads(4)
        assert main(["build", str(GTF), str(tmp_path / "out.parquet")]) == 0
        assert (pa.cpu_count(), pa.io_thread_count()) == (1, 1)

    @pytest.mark.parametrize("partition", [[], ["--partition-cols", "Feature"]])
    def test_output_does_not_depend_on_threads(self, tmp_path, partition):
        texts = []
        for threads in ("1", "4"):
            built, out = tmp_path / f"p{threads}", tmp_path / f"{threads}.gtf"
            build = ["build", str(GTF), str(built), "-t", threads, *partition]
            assert main(build) == 0
            query = ["query", str(built), "--threads", threads, "--output", str(out)]
            assert main(query) == 0
            assert pa.cpu_count() == int(threads)
            texts.append(out.read_text())
        assert texts[0] == texts[1]

    @pytest.mark.parametrize("value", ["0", "-1", "two"])
    def test_invalid_count_is_rejected(self, value):
        with pytest.raises(SystemExit):
            main(["build", "in.gtf", "out.parquet", "--threads", value])


@pytest.mark.parametrize("extension", ["gtf", "gff3", "bed", "tsv", "csv"])
def test_gz_output_is_compressed(tmp_path, extension):
    parquet = tmp_path / "in.parquet"
    gtf_to_parquet(GTF, parquet)
    plain, zipped = tmp_path / f"out.{extension}", tmp_path / f"out.{extension}.gz"
    for output in (plain, zipped):
        assert main(["query", str(parquet), "--output", str(output)]) == 0
    assert gzip.decompress(zipped.read_bytes()) == plain.read_bytes()


def test_version(capsys):
    with pytest.raises(SystemExit) as exit_info:
        main(["--version"])
    assert exit_info.value.code == 0
    assert capsys.readouterr().out == f"gxf2parquet {version('gxf2parquet')}\n"
