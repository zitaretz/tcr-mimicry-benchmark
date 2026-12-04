"""Rank viral-like recurrent beta groups driving Duzagac antigen wells."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.duzagac import build_duzagac_antigen_beta_group_drivers
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--enrichment",
        type=Path,
        default=Path("results/tables/duzagac_antigen_pan_t_enrichment.tsv"),
        help="Duzagac antigen-specific versus pan-T enrichment table.",
    )
    parser.add_argument(
        "--matches",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_beta_group_matches.tsv"),
        help="Per-cell Duzagac beta-group match table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/duzagac_antigen_beta_group_drivers.tsv"),
        help="Output TSV path for viral-like antigen beta-group drivers.",
    )
    args = parser.parse_args()

    drivers = build_duzagac_antigen_beta_group_drivers(
        enrichment=read_table(args.enrichment, dtype=str, low_memory=False),
        matches=read_table(args.matches, dtype=str, low_memory=False),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    drivers.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
