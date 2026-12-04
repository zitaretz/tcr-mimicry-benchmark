"""Score viral-neighbor recurrent LS TCRs by dominant clonotype state."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.duzagac import (
    build_duzagac_tcr_clonotype_state_enrichment,
    build_duzagac_tcr_clonotype_states,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--tcr-states",
        type=Path,
        default=Path("data/processed/duzagac_single_cell_tcr_states.tsv"),
        help="Paired Duzagac TCR cells with joined Seurat states.",
    )
    parser.add_argument(
        "--matches",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_beta_group_matches.tsv"),
        help="Duzagac recurrent-beta/viral-neighbor cell matches.",
    )
    parser.add_argument(
        "--clonotype-states-out",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_clonotype_states.tsv"),
        help="Output Duzagac clonotypes with dominant Seurat states.",
    )
    parser.add_argument(
        "--enrichment-out",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_clonotype_state_enrichment.tsv"),
        help="Output dominant-state enrichment table.",
    )
    args = parser.parse_args()

    clonotype_states = build_duzagac_tcr_clonotype_states(
        tcr_states=read_table(args.tcr_states, dtype=str, low_memory=False),
        matches=read_table(args.matches, dtype=str, low_memory=False),
    )
    enrichment = build_duzagac_tcr_clonotype_state_enrichment(clonotype_states)

    args.clonotype_states_out.parent.mkdir(parents=True, exist_ok=True)
    clonotype_states.to_csv(args.clonotype_states_out, sep="\t", index=False)

    args.enrichment_out.parent.mkdir(parents=True, exist_ok=True)
    enrichment.to_csv(args.enrichment_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
