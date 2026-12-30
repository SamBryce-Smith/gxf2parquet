# Upstream fixes: gtfreader and pyranges1

Two separate problems, their proposed fixes, and a plan for pull requests. Nothing here has been
posted or changed upstream yet. Checked against gtfreader 0.3.1 and pyranges1 1.5.3.

| | Problem | Where | Effect |
|---|---|---|---|
| 1 | Repeated attributes use a pure-Python parser | gtfreader | Reading is about 5 times slower |
| 2 | `#` inside a value is treated as a comment | gtfreader (GTF) and pyranges1 (GFF3) | Data is lost without a warning |

They need separate issues and pull requests. Problem 1 is a small speed-up that does not change
results. Problem 2 changes results, touches two repositories, and reverses behaviour that existing
tests describe as intended.

## Problem 1: repeated attributes are parsed in pure Python

GTF allows an attribute to appear several times: `tag "basic"; tag "CCDS";`.
`read_gtf(duplicate_attr=True)` keeps all of them, joined by commas. It skips the compiled parser
and uses `to_rows_keep_duplicates`, which builds a dictionary for every row.

GENCODE v50 basic, chr20-22 and chrY (466,179 rows), one thread, Python 3.13:

| | Time | Peak memory |
|---|---|---|
| `duplicate_attr=False` | 2.5-2.8 s | 785-793 MiB |
| `duplicate_attr=True`, now | 15.3-16.8 s | 1,190 MiB |
| `duplicate_attr=True`, with the fix below | 2.5-3.1 s | 783-788 MiB |

### Proposed fix

The compiled parser already sees every value, but overwrites the earlier one. Join them instead.

`gtfreader/_parser.pyx`, in `parse_chunk_columns`:

```diff
-def parse_chunk_columns(lines):
+def parse_chunk_columns(lines, bint keep_duplicates=False):
...
+    cdef object value
+    cdef dict joined
...
+    joined = {}
...
-            col[row_i] = _value_at(s, val_start, val_end, last_values, caches, index)
+            value = _value_at(s, val_start, val_end, last_values, caches, index)
+            if keep_duplicates and col[row_i] is not None:
+                value = (<str> col[row_i]) + "," + (<str> value)
+                # Share equal strings, as _value_at does for single values.
+                if len(joined) < VALUE_CACHE_CAP:
+                    value = joined.setdefault(value, value)
+                else:
+                    value = joined.get(value, value)
+            col[row_i] = value
```

`gtfreader/readers.py`, in `_parse_attributes_compiled`:

```diff
-    if duplicate_attr:
+    if duplicate_attr and ignore_bad:
         return to_rows_keep_duplicates(attribute_column, ignore_bad=ignore_bad)
...
-        _parse_chunk_columns_compiled(attribute_column.to_numpy(copy=False)),
+        _parse_chunk_columns_compiled(attribute_column.to_numpy(copy=False), duplicate_attr),
```

**Already tried** in a local copy, with the same logic: gtfreader's 196 tests pass, and the result is
identical to today's on the GENCODE subset and on the first 200,000 rows of Ensembl 113.

**Known difference:** the two parsers disagree on malformed text. For a value with no closing quote,
the Python parser keeps the rest of the line and the compiled parser drops the attribute. The
compiled parser already does this with `duplicate_attr=False`. Mention it in the pull request.

## Problem 2: `#` inside a value drops the rest of the row

Rows with a `#` inside a value, in the human annotation:

| Source | GTF | GFF3 |
|---|---|---|
| RefSeq GRCh38.p14 (GCF_000001405.40-RS_2026_11) | 4 of 4,742,498 | **8,448 of 4,946,493** |
| Ensembl 113 | 0 of 4,102,290 | 0 of 4,090,980 |
| GENCODE v50 basic | 0 | 0 of 7,395,045 |

### GFF3 example

The RefSeq GFF3 includes regulatory regions that the GTF lacks. Almost all affected rows are silencers
(4,806) and enhancers (3,621). The first one, shortened:

```
NC_000001.11  RefSeqFE  silencer  632109  632403  .  .  .  ID=id-GeneID:121967041-3;Dbxref=GeneID:121967041;Note=tiled region #5852%3B K562 Repressive DNase matched - State 24:Quies;experiment=...;function=represses a minimal TATA promoter ...;gbkey=regulatory;regulatory_class=silencer
```

`pyranges1.read_gff3` returns `tiled region ` as the note, and nothing for `experiment`, `function`,
`gbkey` or `regulatory_class`. Of the 8,448 rows, 8,435 lose whole attributes and the others have a
shortened value. There is no warning.

### GTF example

The last row of `tests/refseq.hash_in_value.gtf` in this repository, shortened:

```
NC_000008.11  BestRefSeq  gene  56300005  56320175  .  -  .  gene_id "SDR16C5"; ... gene_synonym "EPHD-2"; gene_synonym "RDH#2"; gene_synonym "RDH-E2"; gene_synonym "RDHE2"; gene_synonym "retSDR2";
```

`read_gtf(duplicate_attr=True)` returns `EPHD-2,RDH` for `gene_synonym`. Three synonyms are lost, one
is wrong, and there is no warning. All four rows:

| Gene | Value | Result now |
|---|---|---|
| TEX46 | `TEX#` | `C1orf234,TEX` |
| GRPEL1 | `mt-GrpE#1` | `GrpE,HMGE,mt-GrpE` |
| GRPEL2 | `Mt-GrpE#2` | `Mt-GrpE` |
| SDR16C5 | `RDH#2` | `EPHD-2,RDH` |

Any attribute after the `#` is lost as well. RefSeq happens to put `gene_synonym` last.

### Cause

Both packages first read the file with pyarrow, which handles these rows correctly. If `_contains_hash`
then finds a `#` in any field, they discard that result and read the whole file again with
`pandas.read_csv(comment="#")`, which cuts each line at the first `#`, quoted or not. One such
value therefore also sends the whole file down the slower path. The comments in the code show that
matching pandas was deliberate, so this is a change of behaviour and not a slip.

pyranges1 has its own copy of this code for GFF3 (`_arrow_read_csv` and `read_gff3` in
`readers.py`).

### What the formats allow

| Format | Comments after a feature on the same line | So a `#` in the attributes is |
|---|---|---|
| GTF2.2 | [Allowed](https://sources.debian.org/src/genometools/1.6.2%2Bds-3/doc/notes/GTF22.html) (copy of the specification) | Data inside quotes, otherwise the start of a comment |
| GFF3 | [Not allowed](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) | Always data |

It is therefore not enough to skip only the lines that start with `#`. For GTF, that would turn
`level 2; # checked by hand` into an attribute named `#`.

### Proposed fix

Not tried yet. The same rule must hold for both the pyarrow and the pandas path, because gtfreader's
tests require them to agree.

**gtfreader (GTF)**

1. **pyarrow path.** Stop declining a file because of a `#` in the attribute column. Instead, remove
   comments from the rows that contain one, using the rule above. Keep declining if a `#` is in
   another column; this also covers a comment line that happens to have nine fields.
2. **pandas path** (pyarrow missing, `nrows` set, or an unusual file). Drop `comment="#"`. Pass pandas a
   text stream that leaves out lines starting with `#` and removes comments from other lines that
   contain one. Lines without `#` pass through unchanged. `nrows` still counts data rows only.
3. **Share one helper** between the paths, for example:

   ```python
   _BEFORE_COMMENT = re.compile(r'(?:[^"#]|"[^"]*(?:"|$))*')


   def strip_comment(text: str) -> str:
       """Remove a comment that follows a feature. A "#" inside quotes is data."""
       return _BEFORE_COMMENT.match(text).group() if "#" in text else text
   ```

   gxf2parquet uses this expression in `_gtf_reader.py`, with tests.

**pyranges1 (GFF3)**

1. In `read_gff3`, accept a pyarrow result with `#` in the attribute column as it is.
2. In the pandas path, leave out only the lines that start with `#`. The existing handling of
   `##FASTA` stays.
3. `_arrow_read_csv` is shared with other formats, so make this an option used by `read_gff3` only.

**Question for the maintainers:** is anyone relying on `#` ending a line inside an unquoted GTF value?
The proposal keeps that behaviour.

## Plan

Three pull requests, which do not depend on each other. C prevents the most data loss, so give it
priority over B.

| PR | Repository | Content |
|---|---|---|
| A | `pyranges/gtfreader` | Problem 1 |
| B | `pyranges/gtfreader` | Problem 2, GTF |
| C | `pyranges/pyranges1` | Problem 2, GFF3 |

### Step 1: open the issues

One issue per problem, with the example and table above. For problem 2, ask whether the quote rule is
acceptable **before** writing PR B, as it reverses deliberate behaviour. PR A can start right away.

### Step 2: set up the fork

Set `GH_USER` to the account that owns the fork:

```bash
git clone https://github.com/$GH_USER/gtfreader.git && cd gtfreader
```

```bash
git remote add upstream https://github.com/pyranges/gtfreader.git && git fetch upstream
```

```bash
uv venv -p 3.13 && uv pip install -e ".[fast-io]" pytest && .venv/bin/python -m pytest -q
```

- The last command builds the extension, so it needs a C compiler. **Run it again after every change to
  `_parser.pyx`**, or the tests will use the old build.
- Confirm that all tests pass before changing anything. The published 0.3.1 has 196.
- Check that both problems still exist on the main branch. It may be ahead of 0.3.1.
- Create one branch per pull request from the upstream default branch.

### Step 3: save today's results

Before changing any code, save the output of `read_gtf` for each file below, with
`duplicate_attr=True` and `False`. These are the reference for steps 4 and 5.

| File | Why |
|---|---|
| GENCODE v50 basic, chr20-22 and chrY (`benchmarks/fetch_data.py` here) | Repeated `tag` and `ont`; unquoted numbers |
| Ensembl 113 `Homo_sapiens.GRCh38.113.chr.gtf.gz` | `tag` split by `ccds_id` |
| RefSeq `GRCh38_latest_genomic.gtf.gz` | Repeated `db_xref` and `gene_synonym`; semicolons and `#` inside values |
| `tests/refseq.hash_in_value.gtf` here | The four `#` rows, and one normal row |

### Step 4: PR A, repeated attributes

1. **Write tests first**, next to the existing ones in `tests/test_attribute_parsers.py`. For every entry
   in its list of cases, `parse_chunk_columns(lines, keep_duplicates=True)` must equal
   `to_rows_keep_duplicates`. Add cases for repeats that are not adjacent, three or more repeats, empty
   repeated values (`tag ""; tag "x";`), a repeat of an unquoted value, and a comma inside a repeated
   value.
2. Add a test that the compiled path is used, by replacing `to_rows_keep_duplicates` with a function
   that raises an error. Without it, a return to the slow path would go unnoticed.
3. Apply the fix and rebuild.
4. Compare with step 3. GENCODE and Ensembl must be identical. For RefSeq, the only difference should be
   the TEX46 row, caused by problem 2.
5. Measure time and memory for both `duplicate_attr` settings, three runs each. `False` must not get
   slower.

### Step 5: PR B, `#` in GTF values

1. **Write tests first.** Each runs with pyarrow, without it, and with `nrows`:

   | Attributes | Expected |
   |---|---|
   | The four RefSeq rows | All synonyms complete, as listed in the source |
   | `gene_id "a"; note "b #1"; gene_name "c";` | `note` is `b #1`, `gene_name` is `c` |
   | `gene_id "a"; level 2; # by hand` | `level` is `2`, and there is no `#` column |
   | `gene_id "a"; note "b #1"; # by "hand"` | `note` is `b #1`, and there is no `#` column |
   | `# comment` between rows | Row left out, as now |
   | A comment line with nine fields | Row left out, as now |

2. **Update the tests that describe the old behaviour** in `tests/test_arrow_parity.py`:
   - `test_fast_path_declines`: remove "hash inside an attribute", as this file is now accepted. Keep
     "hash inside a comment line with nine fields".
   - `test_declined_files_still_read`: move the `grade #2` example to a test that both readers agree
     **and** that `note` is `grade #2`. Agreement alone passes today, with both of them wrong.
3. Apply the fix to both paths.
4. Compare with step 3. GENCODE and Ensembl must be identical, as they contain no `#`. In RefSeq,
   **exactly 4 rows** must differ, only in `gene_synonym`, with the values above.
5. Check those rows against the source text, not only against the old output:

   ```bash
   zcat GRCh38_latest_genomic.gtf.gz | grep -v '^#' | grep '#'
   ```

6. Time RefSeq before and after. It should get faster, because it stays on the pyarrow path. GENCODE
   must not get slower.

### Step 6: PR C, `#` in GFF3 values

1. Fork and set up `pyranges/pyranges1` as in step 2. Save the output for the RefSeq
   `GRCh38_latest_genomic.gff.gz` and the GENCODE v50 basic GFF3.
2. Add tests: `ID=a;note=b #1;gene_name=c` keeps everything, with and without pyarrow and with `nrows`.
   Comment lines, directives, `###` and `##FASTA` behave as before.
3. Update the two "hash inside an attribute" cases in `tests/unit/test_readers.py`.
4. Apply the fix. GENCODE must be identical. In RefSeq, exactly the 8,448 rows with a `#` must differ:

   ```bash
   zcat GRCh38_latest_genomic.gff.gz | grep -v '^#' | grep -c '#'
   ```

   Check that 8,428 of them regain `regulatory_class`, and compare a few with the source text.
5. Run the full test suite: other formats share `_arrow_read_csv`.

### Step 7: check with gxf2parquet

Before opening each pull request, install the fork here and run the tests:

```bash
uv pip install -e ../gtfreader && uv run --no-sync pytest tests/test_upstream_triggers.py
```

The matching trigger must **fail with `XPASS(strict)`**: 1 for PR A, 2 for PR B, 3 for PR C (with the
pyranges1 fork installed). The others must not. Afterwards, `uv sync` restores the released versions.

### Step 8: open the pull requests

Each one should contain a link to its issue, the smallest failing example, results before and after, the
files compared with their row counts, and any known difference in behaviour. In PR B and C, state
clearly that results change for files with `#` in a value.

### Step 9: after the release

Follow "Temporary code" in [RELEASING.md](RELEASING.md#temporary-code).
