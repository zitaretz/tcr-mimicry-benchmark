"""Rerun the recurrent LS beta-group null after withholding viral species."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import build_recurrent_viral_species_sensitivity
from tcrmimicry.figures import (
    plot_recurrent_viral_species_sensitivity,
    save_recurrent_viral_species_sensitivity_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import render_recurrent_viral_species_sensitivity_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--clinical-summary",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_neighbor_clinical_summary.tsv"),
        help="Per-row broad recurrent viral-neighbor clinical summary TSV.",
    )
    parser.add_argument(
        "--recurrent-neighbors",
        type=Path,
        default=Path("data/processed/ls_recurrent_viral_neighbors.tsv"),
        help="Full recurrent LS-to-viral neighbor TSV.",
    )
    parser.add_argument(
        "--permutation-count",
        type=int,
        default=1000,
        help="Number of HLA, length, and publicness-stratified shuffles.",
    )
    parser.add_argument(
        "--random-state",
        type=int,
        default=13,
        help="Seed for deterministic stratified shuffles.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_species_sensitivity.tsv"),
        help="Output TSV path for viral-species sensitivity rows.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/ls_recurrent_viral_species_sensitivity.png"),
        help="Output PNG path for viral-species sensitivity.",
    )
    parser.add_argument(
        "--report-out",
        type=Path,
        default=Path("results/reports/ls_recurrent_viral_species_sensitivity.md"),
        help="Output Markdown report path.",
    )
    args = parser.parse_args()

    sensitivity = build_recurrent_viral_species_sensitivity(
        recurrent_viral_clinical_summary=read_table(args.clinical_summary),
        recurrent_viral_neighbors=read_table(args.recurrent_neighbors),
        permutation_count=args.permutation_count,
        random_state=args.random_state,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    sensitivity.to_csv(args.out, sep="\t", index=False)

    figure = plot_recurrent_viral_species_sensitivity(sensitivity)
    save_recurrent_viral_species_sensitivity_figure(figure, args.figure_out)

    args.report_out.parent.mkdir(parents=True, exist_ok=True)
    args.report_out.write_text(
        render_recurrent_viral_species_sensitivity_markdown(sensitivity)
    )


if __name__ == "__main__":
    main()
