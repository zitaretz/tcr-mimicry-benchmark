"""Test viral beta-neighbor enrichment among pre-vaccine-recalled PDAC TCRs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_pdac_vaccine_recall_viral_enrichment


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
        default=Path("results/tables/pdac_vaccine_recall_viral_enrichment.tsv"),
        help="Output TSV path for PDAC pre-vaccine recall enrichment.",
    )
    args = parser.parse_args()

    enrichment = build_pdac_vaccine_recall_viral_enrichment(
        paired_tcrs=read_table(args.paired_tcrs),
        viral_tcrs=read_table(args.viral_tcrs),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    enrichment.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
