"""Sweep expanded-clone cutoffs for PDAC pre-vaccine recall enrichment."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_pdac_vaccine_recall_viral_expansion_sensitivity


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--paired-tcrs",
        type=Path,
        default=Path("data/processed/pdac_vaccine_paired_tcrs.tsv"),
        help="Paired public PDAC alpha-beta TCR table.",
    )
    parser.add_argument(
        "--viral-tcrs",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Normalized viral TCR specificity table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/pdac_vaccine_recall_expansion_sensitivity.tsv"),
        help="Output TSV path for expanded-clone recall enrichment sensitivity.",
    )
    args = parser.parse_args()

    sensitivity = build_pdac_vaccine_recall_viral_expansion_sensitivity(
        paired_tcrs=read_table(args.paired_tcrs),
        viral_tcrs=read_table(args.viral_tcrs),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    sensitivity.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
