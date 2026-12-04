"""Normalize public RCC vaccine-expanded TRB clonotypes from Braun Table 6."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_rcc_vaccine_expanded_tcrs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--clonotypes",
        type=Path,
        default=Path("data/raw/rcc_vaccine/41586_2024_8507_MOESM8_ESM.csv"),
        help="Braun 2025 Supplementary Table 6 CSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/rcc_vaccine_expanded_tcrs.tsv"),
        help="Output TSV path for normalized public RCC vaccine-expanded TRB chains.",
    )
    args = parser.parse_args()

    expanded_tcrs = build_rcc_vaccine_expanded_tcrs(read_table(args.clonotypes))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    expanded_tcrs.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
