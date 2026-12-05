"""Summarize post-vaccine PDAC TCRs found before vaccine."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_pdac_vaccine_preexisting_clone_summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--paired-tcrs",
        type=Path,
        default=Path("data/processed/pdac_vaccine_paired_tcrs.tsv"),
        help="Paired public PDAC alpha-beta TCR table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/pdac_vaccine_preexisting_clone_summary.tsv"),
        help="Output TSV path for exact pre-vaccine alpha-beta recall counts.",
    )
    args = parser.parse_args()

    summary = build_pdac_vaccine_preexisting_clone_summary(
        read_table(args.paired_tcrs)
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
