"""Build viral-target strata for recurrent LS beta-group neighbors."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import build_recurrent_viral_target_summary
from tcrmimicry.figures import (
    plot_recurrent_viral_target_summary,
    save_recurrent_viral_target_summary_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import render_recurrent_viral_target_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--beta-group-summary",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_beta_group_summary.tsv"),
        help="Epitope-specific recurrent LS TCR-beta group summary TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_target_summary.tsv"),
        help="Output TSV path for best viral target strata.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/ls_recurrent_viral_target_summary.png"),
        help="Output PNG path.",
    )
    parser.add_argument(
        "--report-out",
        type=Path,
        default=Path("results/reports/ls_recurrent_viral_target_summary.md"),
        help="Output Markdown report path.",
    )
    args = parser.parse_args()

    target_summary = build_recurrent_viral_target_summary(
        read_table(args.beta_group_summary)
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    target_summary.to_csv(args.out, sep="\t", index=False)

    figure = plot_recurrent_viral_target_summary(target_summary)
    save_recurrent_viral_target_summary_figure(figure, args.figure_out)

    args.report_out.parent.mkdir(parents=True, exist_ok=True)
    args.report_out.write_text(
        render_recurrent_viral_target_markdown(target_summary)
    )


if __name__ == "__main__":
    main()
