"""Join Duzagac antigen beta-group drivers to Seurat cell states."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.duzagac import build_duzagac_antigen_beta_group_driver_states
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--drivers",
        type=Path,
        default=Path("results/tables/duzagac_antigen_beta_group_drivers.tsv"),
        help="Duzagac antigen beta-group driver table.",
    )
    parser.add_argument(
        "--matches",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_beta_group_matches.tsv"),
        help="Per-cell Duzagac beta-group match table.",
    )
    parser.add_argument(
        "--tcr-states",
        type=Path,
        default=Path("data/processed/duzagac_single_cell_tcr_states.tsv"),
        help="Duzagac paired alpha-beta TCR cells joined to Seurat states.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/duzagac_antigen_beta_group_driver_states.tsv"),
        help="Output TSV path for driver state annotations.",
    )
    args = parser.parse_args()

    driver_states = build_duzagac_antigen_beta_group_driver_states(
        drivers=read_table(args.drivers, dtype=str, low_memory=False),
        matches=read_table(args.matches, dtype=str, low_memory=False),
        tcr_states=read_table(args.tcr_states, dtype=str, low_memory=False),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    driver_states.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
