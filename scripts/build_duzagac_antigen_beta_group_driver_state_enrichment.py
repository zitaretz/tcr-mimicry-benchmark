"""Compare Duzagac beta-driver states with their antigen-well baselines."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.duzagac import (
    build_duzagac_antigen_beta_group_driver_state_enrichment,
)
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
        default=Path(
            "results/tables/duzagac_antigen_beta_group_driver_state_enrichment.tsv"
        ),
        help="Output TSV path for driver state-vs-baseline enrichment.",
    )
    args = parser.parse_args()

    enrichment = build_duzagac_antigen_beta_group_driver_state_enrichment(
        drivers=read_table(args.drivers, dtype=str, low_memory=False),
        matches=read_table(args.matches, dtype=str, low_memory=False),
        tcr_states=read_table(args.tcr_states, dtype=str, low_memory=False),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    enrichment.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
