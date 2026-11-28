"""Build a matched null for broad recurrent LS viral-neighbor hits."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import build_recurrent_viral_stratified_null
from tcrmimicry.figures import (
    plot_recurrent_viral_stratified_null,
    save_recurrent_viral_stratified_null_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import render_recurrent_viral_stratified_null_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--clinical-summary",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_neighbor_clinical_summary.tsv"),
        help="Per-clonotype broad recurrent viral-neighbor clinical summary TSV.",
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
        default=Path("results/tables/ls_recurrent_viral_stratified_null.tsv"),
        help="Output TSV path.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/ls_recurrent_viral_stratified_null.png"),
        help="Output PNG path.",
    )
    parser.add_argument(
        "--report-out",
        type=Path,
        default=Path("results/reports/ls_recurrent_viral_stratified_null.md"),
        help="Output Markdown report path.",
    )
    args = parser.parse_args()

    null = build_recurrent_viral_stratified_null(
        recurrent_viral_clinical_summary=read_table(args.clinical_summary),
        permutation_count=args.permutation_count,
        random_state=args.random_state,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    null.to_csv(args.out, sep="\t", index=False)

    figure = plot_recurrent_viral_stratified_null(null)
    save_recurrent_viral_stratified_null_figure(figure, args.figure_out)

    args.report_out.parent.mkdir(parents=True, exist_ok=True)
    args.report_out.write_text(render_recurrent_viral_stratified_null_markdown(null))


if __name__ == "__main__":
    main()
