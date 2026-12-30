# Benchmarks

Measures wall time, CPU time, peak memory and output size of `gxf2parquet` commands on
pinned, verified data, using GNU `time -v`. Results are appended to TSV files tracked in
git so that commits can be compared. For development only; not part of the package.

Linux only. [pixi](https://pixi.sh) supplies the system tools (`pixi.lock` pins them).

`gxf2parquet` is timed from the **current source in `src/`**: `uv sync` installs it in
editable mode, so changes take effect without reinstalling, including uncommitted ones
(those rows are marked `dirty`). Its dependencies come from the repository's `uv.lock`, so
each commit is timed with the versions it declares.

## Usage

Run these from `benchmarks/`. `bench` downloads the data it needs.

```bash
pixi run bench --label "what changed"
```

```bash
pixi run bench --scenario build --scenario export_gtf --runs 5
```

Time any other command, without adding to the committed results:

```bash
pixi run bench --results-dir /tmp/bench -- gxf2parquet build {gtf} {outdir}/out.parquet --compression snappy
```

Download only:

```bash
pixi run fetch
```

## Data

GENCODE human release 50, basic annotation, checked against GENCODE's `MD5SUMS`.

| `--dataset` | Content | Rows | GTF size | Use |
|---|---|---|---|---|
| `subset` (default) | chr20, chr21, chr22, chrY | 466,179 | 199 MB | Everyday comparisons |
| `full` | complete file | about 7.4 million | about 3.2 GB | Release comparisons |

`full` has not been tried yet, and may need more memory than a small machine has.

Files go to `data/` (git-ignored). `manifests/` holds checksums for the download and for
each variant: a file that matches is not created again, and one that differs is an error unless you pass
`--update-manifest`. A sorted, bgzipped and indexed copy is derived for tabix.

## Scenarios

| Scenario | What is timed |
|---|---|
| `build`, `build_partitioned` | GTF to Parquet; partitioned by Chromosome and Feature |
| `export_gtf` | Whole Parquet file back to GTF |
| `query_region` | 1 Mb of chr21 to GTF |
| `query_filter` | Exons of protein-coding genes to GTF |
| `query_ids` | The 200 genes in `gene_ids.txt` to GTF |
| `baseline_pyranges_*` | The same three queries with plain pyranges1, reading the GTF |
| `baseline_tabix_region` | The same region with tabix |

`gene_ids.txt` is a fixed list, so every commit is timed on the same genes. The IDs are
neither random nor the first 200: they are evenly spaced through the 5,524 genes of the
subset in file order (every 27th or 28th), so they are spread over all four chromosomes.

`baseline_pyranges_region` filters with a boolean mask on the coordinates, which may not
be the best way to run a region query in pyranges1. `gr.overlap()` with a one-interval
PyRanges, or `gr.loci["chr21", start:end]`, are more idiomatic. The choice hardly affects
this benchmark, because reading the GTF takes nearly all of the time. Measured once with
pyranges1 1.3.8 on the subset:

| Step | Time | Rows |
|---|---|---|
| `read_gtf` | 14.9 s | 466,179 |
| Boolean mask (used here) | 21 ms | 7,485 (contained) |
| `gr.loci` | 23 ms | 7,493 (overlapping) |
| `gr.overlap()` | 59 ms | 7,493 (overlapping) |

It would matter when running many queries on annotations that are already in memory,
which these scenarios do not cover.

## Results

`results/runs.tsv` has one row per run, `results/summary.tsv` one row of medians per
scenario and invocation.

- **Compare rows only from the same machine**, and use `--label` for cloud or CI runs.
- Commit code first: rows from uncommitted changes are marked `dirty`. Commit only
  results worth keeping.
- `threads` is empty for commands that take no thread count, including all v0.1.1 rows.
  `cpu_list` shows the CPUs
  used if the run was pinned with `--cpu-list`.
- For commands with several processes, peak memory is that of the largest process, not
  the total. Threads are fully counted.
- Checking the data reads it just before timing, so the file cache is usually warm.
- A run is stopped after `--timeout` seconds and nothing is recorded for its scenario.
  pyarrow before 25.0.0 can hang while Python exits, after its output is complete
  ([GH-49942](https://github.com/apache/arrow/issues/49942)). This was seen in
  `build_partitioned`; run the affected scenario again.
- GNU time has a resolution of 0.01 s, which is about what the tabix query takes.
- `query_region` and `baseline_pyranges_region` return features fully inside the region
  (7,485 rows). tabix also returns those that overlap its edges (7,493 rows).
