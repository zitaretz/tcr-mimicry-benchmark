"""Classify Duzagac antigen wells by viral-like beta-driver concentration."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.duzagac import summarize_duzagac_antigen_beta_group_well_modes
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--driver-states",
        type=Path,
        default=Path("results/tables/duzagac_antigen_beta_group_driver_states.tsv"),
        help="Duzagac antigen beta-group driver state TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/duzagac_antigen_beta_group_well_modes.tsv"),
        help="Output TSV path for per-well beta-driver modes.",
    )
    args = parser.parse_args()

    well_modes = summarize_duzagac_antigen_beta_group_well_modes(
        read_table(args.driver_states, dtype=str, low_memory=False),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    well_modes.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
