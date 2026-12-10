"""Screen TG4050 vaccine-TCR beta chains for public viral neighbors."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import (
    build_hnscc_tg4050_viral_beta_neighbors,
    summarize_hnscc_tg4050_viral_beta_neighbors,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--paired-tcrs",
        type=Path,
        default=Path("data/processed/hnscc_tg4050_paired_tcrs.tsv"),
        help="Public TG4050 antigen-sorted paired alpha-beta TCR table.",
    )
    parser.add_argument(
        "--viral-tcrs",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Normalized viral TCR specificity table.",
    )
    parser.add_argument(
        "--max-cdr3b-edit-distance",
        type=int,
        default=1,
        help="Maximum public viral CDR3-beta edit distance to keep.",
    )
    parser.add_argument(
        "--neighbors-per-tcr",
        type=int,
        default=25,
        help="Maximum public viral beta-chain neighbors to keep per TG4050 TCR.",
    )
    parser.add_argument(
        "--neighbors-out",
        type=Path,
        default=Path("results/tables/hnscc_tg4050_viral_beta_neighbors.tsv"),
        help="Output TSV path for TG4050 viral beta-neighbor rows.",
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path("results/tables/hnscc_tg4050_viral_beta_summary.tsv"),
        help="Output TSV path for TG4050 per-antigen viral beta status.",
    )
    args = parser.parse_args()

    paired_tcrs = read_table(args.paired_tcrs)
    neighbors = build_hnscc_tg4050_viral_beta_neighbors(
        paired_tcrs=paired_tcrs,
        viral_tcrs=read_table(args.viral_tcrs),
        max_cdr3b_edit_distance=args.max_cdr3b_edit_distance,
        neighbors_per_tcr=args.neighbors_per_tcr,
    )
    summary = summarize_hnscc_tg4050_viral_beta_neighbors(
        paired_tcrs=paired_tcrs,
        viral_neighbors=neighbors,
    )

    args.neighbors_out.parent.mkdir(parents=True, exist_ok=True)
    neighbors.to_csv(args.neighbors_out, sep="\t", index=False)

    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.summary_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
