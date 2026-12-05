"""Build a real-background matched null for RCC vaccine viral beta hits."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_rcc_vaccine_viral_beta_matched_null


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--expanded-tcrs",
        type=Path,
        default=Path("results/tables/rcc_vaccine_expanded_tcrs.tsv"),
        help="Normalized Braun 2025 RCC DTH beta-chain clonotypes.",
    )
    parser.add_argument(
        "--background-tcrs",
        type=Path,
        default=Path("data/processed/duzagac_single_cell_paired_tcrs.tsv"),
        help="Observed background TCR-beta chains for length/TRBJ-matched sampling.",
    )
    parser.add_argument(
        "--viral-tcrs",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Normalized viral TCR specificity table.",
    )
    parser.add_argument(
        "--permutation-count",
        type=int,
        default=200,
        help="Number of matched background draws.",
    )
    parser.add_argument(
        "--random-state",
        type=int,
        default=13,
        help="Random seed for deterministic matched sampling.",
    )
    parser.add_argument(
        "--max-cdr3b-edit-distance",
        type=int,
        default=1,
        help="Maximum public viral CDR3-beta edit distance to count.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/rcc_vaccine_viral_beta_matched_null.tsv"),
        help="Output TSV path for RCC matched-null viral beta counts.",
    )
    args = parser.parse_args()

    null = build_rcc_vaccine_viral_beta_matched_null(
        expanded_tcrs=read_table(args.expanded_tcrs),
        background_tcrs=read_table(args.background_tcrs),
        viral_tcrs=read_table(args.viral_tcrs),
        permutation_count=args.permutation_count,
        random_state=args.random_state,
        max_cdr3b_edit_distance=args.max_cdr3b_edit_distance,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    null.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
