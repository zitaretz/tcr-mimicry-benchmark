"""Build a first pMHC-aligned LS-vs-viral Boltz structure overlay."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.structures import (
    build_structure_pair_geometry,
    plot_structure_pair_overlay,
    save_structure_pair_overlay,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--boltz-run-summary",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_run_summary.tsv"),
        help="Boltz run summary TSV.",
    )
    parser.add_argument(
        "--model-inputs",
        type=Path,
        default=Path("results/tables/ls_viral_structure_model_inputs.tsv"),
        help="Full LS-vs-viral structure model input TSV with CDR3 sequences.",
    )
    parser.add_argument(
        "--out-table",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_pair_geometry.tsv"),
        help="Output pair-geometry TSV.",
    )
    parser.add_argument(
        "--out-figure",
        type=Path,
        default=Path("results/figures/ls_viral_boltz_first_pair_overlay.png"),
        help="Output pMHC-aligned overlay PNG for the first completed pair.",
    )
    args = parser.parse_args()

    geometry = build_structure_pair_geometry(
        read_table(args.boltz_run_summary),
        read_table(args.model_inputs),
    )
    args.out_table.parent.mkdir(parents=True, exist_ok=True)
    geometry.to_csv(args.out_table, sep="\t", index=False)

    if geometry.empty:
        return

    figure = plot_structure_pair_overlay(geometry.iloc[0])
    save_structure_pair_overlay(figure, args.out_figure)


if __name__ == "__main__":
    main()
