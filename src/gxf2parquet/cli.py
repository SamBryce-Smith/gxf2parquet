"""Command-line interface for GTF to Parquet conversion."""

import argparse
import sys
import warnings
from importlib.metadata import version
from pathlib import Path

import pyranges1 as pr

from .convert import (
    detect_format,
    gff_to_parquet,
    gtf_to_parquet,
    write_gxf_parquet,
)
from .filters import parse_filter, parse_strand
from .query import query_gxf_parquet
from .read import is_zero_based, read_source_format
from .schema import get_preset
from .write import (
    CORE_BED_COLUMNS,
    CORE_GXF_COLUMNS,
    detect_output_format,
    write_text,
)


def _cmd_build(args: argparse.Namespace) -> int:
    """Handler for the `build` subcommand."""
    if not args.input.exists():
        print(f"Error: Input file not found: {args.input}", file=sys.stderr)
        return 1

    try:
        fmt = detect_format(args.input)
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1

    preset = get_preset(args.preset)

    convert = gtf_to_parquet if fmt == "gtf" else gff_to_parquet
    try:
        convert(
            args.input,
            args.output,
            preset=preset,
            partition_cols=args.partition_cols,
            compression=args.compression,
            zero_based=args.zero_based,
        )
        print(f"Converted {args.input} -> {args.output}")
        return 0
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1


def _cmd_query(args: argparse.Namespace) -> int:
    """Handler for the `query` subcommand."""
    if not args.input.exists():
        print(f"Error: Input file not found: {args.input}", file=sys.stderr)
        return 1

    # Flatten --region lists (action="append" + nargs="+" gives [[r1], [r2, r3], ...])
    regions: list[str] | None = None
    if args.region:
        regions = [r for group in args.region for r in group]

    # Flatten --strand lists and map plus/minus -> +/-
    strands: list[str] = []
    if args.strand:
        raw_strands = [s for group in args.strand for s in group]
        try:
            strands = [parse_strand(s) for s in raw_strands]
        except ValueError as e:
            print(f"Error: {e}", file=sys.stderr)
            return 1

    # Validate strand count: 0 (none), 1 (broadcast), or len(regions) (per-region)
    n_regions = len(regions) if regions else 0
    n_strands = len(strands)
    if n_strands > 1 and n_strands != n_regions:
        print(
            f"Error: {n_strands} strand value(s) given but {n_regions} region(s) "
            f"specified. Provide 0, 1, or exactly {n_regions} strand value(s).",
            file=sys.stderr,
        )
        return 1

    strand_arg: str | list[str] | None
    if n_strands == 0:
        strand_arg = None
    elif n_strands == 1:
        strand_arg = strands[0]
    else:
        strand_arg = strands

    # Parse --filter options (each is a token list [COL, OP, VAL, ...])
    extra_filters = None
    if args.filter:
        try:
            extra_filters = [parse_filter(tokens) for tokens in args.filter]
        except ValueError as e:
            print(f"Error: {e}", file=sys.stderr)
            return 1

    # Determine output format: explicit --output-format > extension > Parquet
    # metadata > "gtf".
    output = args.output
    fmt = (
        args.output_format
        or detect_output_format(output)
        or read_source_format(args.input)
        or "gtf"
    )

    if args.xsv_zero_based and fmt not in ("tsv", "csv"):
        warnings.warn(
            f"--xsv-zero-based is ignored for non-tsv/csv output (format is {fmt!r}).",
            UserWarning,
            stacklevel=2,
        )

    # For gtf/gff3/bed the core columns are always included, so any core columns in
    # --columns are silently ignored (deduplicated). tsv/csv/parquet honour --columns
    # verbatim.
    required = {
        "gtf": CORE_GXF_COLUMNS,
        "gff3": CORE_GXF_COLUMNS,
        "bed": CORE_BED_COLUMNS,
    }.get(fmt, ())
    read_columns = args.columns or None
    if args.columns and required:
        read_columns = list(dict.fromkeys([*required, *args.columns]))

    # The text annotation writers need a PyRanges (0-based); everything else works from
    # a plain DataFrame (1-based).
    as_pyranges = fmt in ("gtf", "gff3", "bed")

    try:
        result = query_gxf_parquet(
            args.input,
            regions=regions,
            strand=strand_arg,
            filters=extra_filters,
            columns=read_columns,
            as_pyranges=as_pyranges,
        )
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1

    try:
        if fmt == "gtf":
            write_text(result.to_gtf(), output)
        elif fmt == "gff3":
            write_text("##gff-version 3\n" + result.to_gff3(), output)
        elif fmt == "bed":
            # keep=True retains non-standard columns as extra fields past the standard 6.
            write_text(result.to_bed(keep=True), output)
        elif fmt in ("tsv", "csv"):
            df = result
            if args.xsv_zero_based:
                df = df.copy()
                df["Start"] = df["Start"] - 1  # 1-based (stored) → 0-based (BED-like)
            sep = "\t" if fmt == "tsv" else ","
            if output is None:
                sys.stdout.write(df.to_csv(sep=sep, index=False, header=True))
            else:
                df.to_csv(str(output), sep=sep, index=False, header=True)
        elif fmt == "parquet":
            if output is None:
                print(
                    "Error: --output is required for parquet format.", file=sys.stderr
                )
                return 1
            missing_core = set(CORE_GXF_COLUMNS) - set(result.columns)
            if missing_core:
                warnings.warn(
                    f"Writing Parquet output without the following core GTF columns: "
                    f"{sorted(missing_core)}. The resulting file will not be convertible "
                    "back to a valid GTF/GFF3.",
                    UserWarning,
                    stacklevel=2,
                )
            # Keep the coordinate base of the input file.
            zero_based = is_zero_based(args.input)
            if zero_based and "Start" in result.columns:
                result["Start"] = result["Start"] - 1
            write_gxf_parquet(
                result,
                output,
                source_format=read_source_format(args.input),
                zero_based=zero_based,
                compression=args.compression,
            )
        else:
            print(f"Error: Unknown output format {fmt!r}.", file=sys.stderr)
            return 1
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1

    return 0


def _positive_int(value: str) -> int:
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return number


def main(argv: list[str] | None = None) -> int:
    """Main entry point for the CLI."""
    parser = argparse.ArgumentParser(
        prog="gxf2parquet",
        description="Convert and query GFF/GTF annotation files in Parquet format.",
    )

    parser.add_argument(
        "--version", action="version", version=f"%(prog)s {version('gxf2parquet')}"
    )

    # Options shared by all subcommands.
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument(
        "-t",
        "--threads",
        type=_positive_int,
        default=1,
        metavar="N",
        help=(
            "Threads for parsing text files and for reading and writing Parquet "
            "(default: 1). Parsing the attribute column always uses one."
        ),
    )

    subparsers = parser.add_subparsers(dest="subcommand")

    # --- build subcommand ---
    build_parser = subparsers.add_parser(
        "build",
        parents=[common],
        help="Convert a GTF/GFF3 file to Parquet format.",
        description=(
            "Convert a GTF/GFF3 annotation file to Parquet format. "
            "The input format is auto-detected from the file extension "
            "(.gtf, .gff, .gff3, with optional .gz)."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
examples:
  # GENCODE GTF (default preset)
  gxf2parquet build gencode.v47.annotation.gtf.gz gencode.parquet

  # Partition by Chromosome and Feature for faster region/feature queries
  gxf2parquet build gencode.v47.annotation.gtf.gz gencode.parquet \\
      --partition-cols Chromosome Feature

  # Ensembl GTF with matching preset
  gxf2parquet build Homo_sapiens.GRCh38.113.gtf.gz ensembl.parquet --preset ensembl

  # GFF3 input (auto-detected), snappy compression
  gxf2parquet build Homo_sapiens.GRCh38.113.gff3.gz ensembl.parquet \\
      --preset ensembl --compression snappy
""",
    )
    build_parser.add_argument(
        "input",
        type=Path,
        help="Input GTF or GFF3 file (may be gzipped)",
    )
    build_parser.add_argument(
        "output",
        type=Path,
        help="Output Parquet file or directory (if partitioned)",
    )
    build_parser.add_argument(
        "--partition-cols",
        nargs="+",
        metavar="COL",
        help="Columns to partition by (e.g., Chromosome Feature)",
    )
    build_parser.add_argument(
        "--compression",
        choices=["zstd", "snappy", "gzip", "none"],
        default="zstd",
        help="Compression codec (default: zstd)",
    )
    build_parser.add_argument(
        "--preset",
        choices=["base", "gencode", "ensembl"],
        default="gencode",
        help="Schema preset for categorical columns (default: gencode)",
    )

    build_parser.add_argument(
        "--zero-based",
        action="store_true",
        help=(
            "Store 0-based, half-open coordinates, for reading the file directly with "
            "pyranges1.read_parquet (default: 1-based, as in GTF/GFF3). gxf2parquet "
            "reads both correctly."
        ),
    )

    # --- query subcommand ---
    query_parser = subparsers.add_parser(
        "query",
        parents=[common],
        help="Query a Parquet annotation file.",
        description=(
            "Query a GXF (GTF/GFF) Parquet file by region, strand, or column filters "
            "and write the results to a file or stdout."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
examples:
  # All genes on chr1, written as GTF to stdout
  gxf2parquet query gencode.parquet --region chr1 --filter Feature eq gene

  # Region query with strand, keep a couple of attribute columns, write to GTF file.
  # Core GTF columns are always included; --columns filters attributes only.
  gxf2parquet query gencode.parquet \\
      --region chr1:11869-14409 --strand plus \\
      --columns gene_name transcript_id \\
      --output chr1_region.gtf

  # BED output — standard 6 columns plus gene_name as an extra field
  gxf2parquet query gencode.parquet \\
      --region chr1:11869-14409 --strand plus \\
      --columns gene_name --output chr1_region.bed

  # TSV output with a header row (1-based coords; add --xsv-zero-based for BED-like)
  gxf2parquet query gencode.parquet \\
      --filter Feature eq transcript \\
      --columns transcript_id gene_id gene_name -of tsv \\
      --output tx2gene.tsv

  # Region query selecting non-standard columns — write to Parquet (breaks GTF layout)
  gxf2parquet query gencode.parquet \\
      --region chr1:11869-14409 --strand plus \\
      --columns Chromosome Start End Strand Feature gene_name \\
      --output chr1_region.parquet

  # Per-region strand: chr1 plus-strand, chr2 minus-strand
  gxf2parquet query gencode.parquet \\
      --region chr1 --region chr2 \\
      --strand plus --strand minus

  # Filter by feature set and gene type (space-separated values for isin)
  gxf2parquet query gencode.parquet \\
      --filter Feature isin exon CDS \\
      --filter gene_type eq protein_coding \\
      --output coding_exons.parquet

  # Whole chromosome, GFF3 output
  gxf2parquet query gencode.parquet --region chr2 --output chr2.gff3
""",
    )
    query_parser.add_argument(
        "input",
        type=Path,
        help="Input Parquet file or directory",
    )
    query_parser.add_argument(
        "--region",
        nargs="+",
        action="append",
        metavar="REGION",
        help=(
            "Genomic region in 'CHROM' or 'CHROM:START-END' format (1-based, closed). "
            "May be repeated; multiple regions are OR-combined."
        ),
    )
    query_parser.add_argument(
        "--strand",
        nargs="+",
        action="append",
        metavar="STRAND",
        help=(
            "Strand filter: 'plus' (+) or 'minus' (-). "
            "A single value is broadcast to all regions. "
            "Multiple values must match the number of --region flags "
            "and are paired positionally."
        ),
    )
    query_parser.add_argument(
        "--filter",
        nargs="+",
        action="append",
        metavar="TOKEN",
        help=(
            "Column filter as 'COL OP VAL [VAL ...]', e.g. --filter Feature eq exon "
            "or --filter gene_type isin protein_coding lncRNA. "
            "Operators: eq, ne, gt, lt, ge, le, isin, notin. "
            "May be repeated; all filters are AND-combined."
        ),
    )
    query_parser.add_argument(
        "--columns",
        nargs="+",
        metavar="COL",
        help=(
            "Columns to include in the output (reads all by default). "
            "For gtf/gff3/bed output the core columns are always included and any "
            "core columns listed here are ignored; the selection then filters "
            "attribute/optional columns only. Use parquet/tsv/csv output to break "
            "from the fixed gtf/gff3/bed column layout."
        ),
    )
    query_parser.add_argument(
        "--output",
        type=Path,
        metavar="FILE",
        help="Output file path. Omit to write to stdout.",
    )
    query_parser.add_argument(
        "-of",
        "--output-format",
        dest="output_format",
        choices=["gtf", "gff3", "bed", "tsv", "csv", "parquet"],
        metavar="FORMAT",
        help=(
            "Output format: gtf, gff3, bed, tsv, csv, or parquet. "
            "Auto-detected from --output extension when omitted; "
            "defaults to the source format stored in Parquet metadata (fallback: gtf)."
        ),
    )
    query_parser.add_argument(
        "--xsv-zero-based",
        dest="xsv_zero_based",
        action="store_true",
        help=(
            "Emit BED-like 0-based Start coordinates for tsv/csv output "
            "(default is 1-based, as stored). Ignored for other formats."
        ),
    )
    query_parser.add_argument(
        "--compression",
        choices=["zstd", "snappy", "gzip", "none"],
        default="zstd",
        help="Compression codec for parquet output (default: zstd)",
    )

    args = parser.parse_args(argv)

    if args.subcommand is None:
        parser.print_help()
        return 0

    # Sizes pyarrow's thread pools, which otherwise use every core.
    pr.set_num_threads(args.threads)

    if args.subcommand == "build":
        return _cmd_build(args)
    if args.subcommand == "query":
        return _cmd_query(args)

    parser.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
