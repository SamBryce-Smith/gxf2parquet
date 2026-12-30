#!/usr/bin/env python3
"""Answer one benchmark query with plain pyranges1: read the GTF, filter, write GTF."""

import argparse
from pathlib import Path

import pyranges1 as pr


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gtf", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--region", metavar="CHROM:START-END", help="1-based, closed")
    parser.add_argument("--feature")
    parser.add_argument("--gene-type")
    parser.add_argument("--gene-ids", type=Path, help="file with one gene ID per line")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    pr.set_num_threads(args.threads)
    gr = pr.read_gtf(args.gtf, duplicate_attr=True)
    if args.region:
        chrom, _, interval = args.region.partition(":")
        start, end = (int(value) for value in interval.split("-"))
        # Fully contained, as gxf2parquet query does. Start is 0-based here.
        gr = gr[
            (gr["Chromosome"] == chrom)
            & (gr["Start"] >= start - 1)
            & (gr["End"] <= end)
        ]
    if args.feature:
        gr = gr[gr["Feature"] == args.feature]
    if args.gene_type:
        gr = gr[gr["gene_type"] == args.gene_type]
    if args.gene_ids:
        gr = gr[gr["gene_id"].isin(args.gene_ids.read_text().split())]
    gr.to_gtf(str(args.output))


if __name__ == "__main__":
    main()
