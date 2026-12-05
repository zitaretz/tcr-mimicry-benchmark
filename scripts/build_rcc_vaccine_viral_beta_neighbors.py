"""Scan RCC vaccine-expanded TCR-beta chains for public viral neighbors."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_rcc_vaccine_viral_beta_neighbors


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--expanded-tcrs",
        type=Path,
        default=Path("results/tables/rcc_vaccine_expanded_tcrs.tsv"),
        help="Normalized Braun 2025 RCC DTH beta-chain clonotypes.",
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
        help="Maximum viral beta-chain neighbors to keep per RCC beta chain.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/rcc_vaccine_viral_beta_neighbors.tsv"),
        help="Output TSV path for RCC vaccine-expanded viral beta neighbors.",
    )
    args = parser.parse_args()

    neighbors = build_rcc_vaccine_viral_beta_neighbors(
        expanded_tcrs=read_table(args.expanded_tcrs),
        viral_tcrs=read_table(args.viral_tcrs),
        max_cdr3b_edit_distance=args.max_cdr3b_edit_distance,
        neighbors_per_tcr=args.neighbors_per_tcr,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    neighbors.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
