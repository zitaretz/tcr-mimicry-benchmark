"""Summarize broad recurrent LS viral-neighbor burden by discovery sample."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import build_recurrent_viral_sample_burden
from tcrmimicry.figures import (
    plot_recurrent_viral_sample_burden,
    save_recurrent_viral_sample_burden_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import render_recurrent_viral_sample_burden_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--clinical-summary",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_neighbor_clinical_summary.tsv"),
        help="Per-row broad recurrent viral-neighbor clinical summary TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_sample_burden.tsv"),
        help="Output TSV path for sample-level viral-neighbor burden.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/ls_recurrent_viral_sample_burden.png"),
        help="Output PNG path for sample-level burden.",
    )
    parser.add_argument(
        "--report-out",
        type=Path,
        default=Path("results/reports/ls_recurrent_viral_sample_burden.md"),
        help="Output Markdown report path.",
    )
    args = parser.parse_args()

    sample_burden = build_recurrent_viral_sample_burden(
        read_table(args.clinical_summary)
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    sample_burden.to_csv(args.out, sep="\t", index=False)

    figure = plot_recurrent_viral_sample_burden(sample_burden)
    save_recurrent_viral_sample_burden_figure(figure, args.figure_out)

    args.report_out.parent.mkdir(parents=True, exist_ok=True)
    args.report_out.write_text(
        render_recurrent_viral_sample_burden_markdown(sample_burden)
    )


if __name__ == "__main__":
    main()
