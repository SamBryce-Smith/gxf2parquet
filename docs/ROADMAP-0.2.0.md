# v0.2.0 roadmap

Plan for [issue #31](https://github.com/SamBryce-Smith/gxf2parquet/issues/31). v0.2.0 adopts
pyranges1 1.5.x, adds a GTF round-trip guarantee, moves region queries to tabix-style overlap,
and makes performance comparable between commits.

| Stage | Content | Status |
|---|---|---|
| 1 | Benchmark harness and v0.1.1 baselines | Merged ([#37](https://github.com/SamBryce-Smith/gxf2parquet/pull/37)) |
| 2 | pyranges1 upgrade, threads, clean-up | Merged ([#38](https://github.com/SamBryce-Smith/gxf2parquet/pull/38)) |
| 3 | Tests and fixtures per GTF source | Planned |
| 4 | Raw attribute column for exact round trips, faster parsing of repeats | Parser in review; raw column pauses for a decision |
| 5 | Region overlap mode | Planned; breaking change |
| 6 | Release | Planned |

## Decisions

| Topic | Decision |
|---|---|
| Round trip | All non-comment rows byte-identical, using a stored raw attribute column. On or off by default is decided after the stage 4 prototype |
| Parquet layer | Keep our own (pyarrow, 1-based, file metadata), with opt-in 0-based output for `pyranges1.read_parquet` |
| Repeated attributes | Stay comma-joined strings; the unused `list_columns` setting is removed |
| Threads | `--threads` on the CLI, default 1. Python functions do not change the process-wide setting |
| Regions | Default becomes tabix-style overlap, with `--region-mode {overlap,contained}` |
| Benchmarks | Linux only. pixi for system tools, `uv.lock` for the package |

**Not in v0.2.0:** a BED file of query regions, `list<string>` columns, a RefSeq preset,
partitioning by Chromosome + Strand + Start, and benchmarks against tools other than tabix and
plain pyranges1.

## Workflow

- One pull request per stage into `dev`, **squash merged**. Then `dev` into `main` with a
  **merge commit**, so that release-please sees every stage.
- release-please builds the changelog from squashed commit messages. Where a stage has several
  user-facing changes, or a `BREAKING CHANGE:` footer, its pull request gives the message to use.
- Benchmark rows name commits from before the squash. Fetch them with
  `git fetch origin pull/<number>/head`.

## Background

pyranges1 1.5.3 does not reproduce the attribute column exactly. Measured on the first
156,000-242,000 rows of each file, parsing and writing attributes only:

| | GENCODE v50 basic | Ensembl 113 | RefSeq (GRCh38 latest) |
|---|---|---|---|
| Byte-identical | 0% | 1.7% | 0% |
| Same key/value pairs, any order | 99.87% | 100% | 0.27% |
| Attributes reordered | 99.3% | 98.3% | 82.1% |
| Other format changes | unquoted numbers gain quotes | `tag`s split by `ccds_id` are regrouped | trailing space is lost |
| Repeated values comma-joined | `ont` | none | `db_xref`, `gene_synonym`, `inference`, `transl_except` |

- Attributes are written in the order in which keys first appear in the file. No fixed order
  works for Ensembl, where `tag` comes both before and after `exon_id`.
- Only repeated `tag` values are split again on output. Some RefSeq values contain commas, so
  their joined values cannot be split reliably.
- `#` header lines are dropped. The round-trip guarantee does not cover them.

**Speed.** `read_gtf` in 1.5.3 is not faster for this package. Keeping repeated attributes
(`duplicate_attr=True`) uses a pure-Python parser. On the benchmark subset (466,179 rows, one
thread):

| Step | Time |
|---|---|
| Split the file into columns (pyarrow) | 0.5 s |
| `read_gtf`, last repeated value only (compiled parser) | 2.0 s |
| `read_gtf`, all repeated values (used here) | 14.5 s |
| Set dtypes and write Parquet | 0.8 s |

A compiled parser that keeps repeated values makes `build` about four times faster. Until gtfreader
has one, a temporary reader here makes it about twice as fast; see [upstream-fixes.md](upstream-fixes.md).

**Data loss.** If a value contains `#`, the reader drops the rest of that row's attributes without
a warning, in GTF and GFF3. This also happens with pyranges1 1.3.8. It affects 4 of 4,742,498 rows
in the RefSeq GTF (GRCh38 latest) and 8,448 of 4,946,493 in its GFF3, mostly enhancers and silencers.
Ensembl 113 and GENCODE v50 basic have none. The temporary reader fixes
it for GTF; GFF3 waits for pyranges1.

## Stage 1: benchmark harness

Done. See [benchmarks/README.md](../benchmarks/README.md).

## Stage 2: pyranges1 upgrade and clean-up

- Require `pyranges1>=1.5.3` and `pyarrow>=25.0.1`. Older pyarrow can hang while Python exits
  after a partitioned build ([GH-49942](https://github.com/apache/arrow/issues/49942)).
- Add `--threads`, `--zero-based` / `zero_based` and `--version`.
- Fix `.gz` output for gtf, gff3 and bed; queries on partitioned datasets without an output
  format; and the source format being lost when a query writes Parquet.
- Share the build and read code paths. Remove `list_columns`. Correct the documentation.
- Benchmark with 1 and 4 threads.

**Checks:** files built by v0.1.1 read identically; results do not depend on the thread count or
the stored coordinate base; `pyranges1.read_parquet` reads a 0-based file correctly.

## Stage 3: tests

- Add minimal real fixtures of one or two genes, noting source and release: GENCODE with and
  without repeated `ont`, Ensembl with a `tag` / `ccds_id` / `tag` row, RefSeq with repeated
  `db_xref`, a `transl_except` row and a semicolon inside a value, and GFF3.
- Integration tests for every fixture:
  - GTF to Parquet to GTF keeps the key/value pairs of each row, in row order. Repeated `ont` and
    RefSeq are strict expected failures, so that a fix in pyranges1 is noticed.
  - Parquet to Parquet queries keep content and metadata.
  - Queries match a plain line filter of the source text.
- Remove the tests in `test_convert.py` that these replace, listing each one in the pull request.

## Stage 4: raw attribute column

1. **Prototype, not merged.** Read the attribute column separately and align it with the parsed
   rows. For GENCODE, Ensembl, RefSeq and GFF3, report Parquet size with and without it, source
   `.gz` size, and build and export time and memory.
   Also compare ways to keep repeated attributes without the pure-Python parser. This part is done:

   | GENCODE subset, one thread | Read time | Peak memory |
   |---|---|---|
   | Current `read_gtf(duplicate_attr=True)` | 15.3-16.8 s | 1,190 MiB |
   | A: here, in Python. Fast parser, then repair rows with repeats from the raw text | 7.8-8.1 s | 1,285 MiB |
   | B: in gtfreader. Its compiled parser joins repeats instead of overwriting them | 2.5-3.1 s | 785 MiB |

   With B, a whole `build` takes 2.9-3.5 s instead of 14.9-15.6 s and writes an identical table.
   A and B match the current reader on this subset and on 200,000 rows each of Ensembl and RefSeq,
   apart from one RefSeq cell that the `#` problem had already cut short.

   **Decided:** ship A now as temporary code, and propose B to gtfreader. Tests signal when A can be
   removed; see [RELEASING.md](RELEASING.md#temporary-code).
2. **Decision.** Raw column on or off by default, whether GFF3 is included, and whether the column is hidden
   from tsv, csv and Python output unless requested.
3. **Implement.** GTF export writes the raw text if it is present and `--columns` is not used.
   Otherwise it rebuilds the attributes and warns that order and quoting may differ. A build flag
   changes the default.
4. Draft upstream issues: repeated attributes other than `tag` in `to_gtf` (pyranges1), option B and
   the `#` problem ([upstream-fixes.md](upstream-fixes.md)).

**Checks:** every fixture, and the benchmark subset, round-trips byte for byte apart from `#` lines.

## Stage 5: region overlap mode

- `overlap` (new default) returns features sharing at least one base with the region, as tabix
  does. `contained` keeps the v0.1.x behaviour.
- Available as `--region-mode` and `query_gxf_parquet(region_mode=...)`.
- Announce it as a breaking change in the changelog and README. Move the pyranges1 benchmark
  baseline to an overlap method too.

**Checks:** on the benchmark subset, results match tabix row for row. Features touching the region
by one base are included, adjacent ones are not, and a feature matching two regions appears once.

## Stage 6: release

- Run release-please on pushes to `main`. It currently runs only when a release is published, so it
  never bumps the version: the `v0.1.1` tag published 0.1.0 to PyPI.
- Set `bump-minor-pre-major`, so that the breaking change gives 0.2.0 and not 1.0.0, and set the
  manifest to 0.1.1. Refuse to publish if the tag and package version differ.
- README: explain what this package adds over `PyRanges.to_parquet`, and the limits of the
  round-trip guarantee.
- Merge `dev` into `main`, then the release pull request, which publishes to PyPI.

**Checks:** the release pull request proposes exactly 0.2.0, and the built package installs in a
clean environment and reports that version.
