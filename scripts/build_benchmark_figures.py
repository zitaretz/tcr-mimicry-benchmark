"""Build PNG figures for the v0.1 LS-vs-viral benchmark report."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import build_report_figures, save_report_figures
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--positive-clones",
        type=Path,
        default=Path("results/tables/ls_viral_report_positive_clones.tsv"),
        help="Positive clone report TSV.",
    )
    parser.add_argument(
        "--positive-viral-species",
        type=Path,
        default=Path("results/tables/ls_viral_report_positive_viral_species.tsv"),
        help="Positive viral species report TSV.",
    )
    parser.add_argument(
        "--baseline-leaderboard",
        type=Path,
        default=Path("results/tables/ls_viral_report_baseline_leaderboard.tsv"),
        help="Baseline leaderboard report TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/figures"),
        help="Directory for PNG figures.",
    )
    args = parser.parse_args()

    figures = build_report_figures(
        positive_clones=read_table(args.positive_clones),
        positive_viral_species=read_table(args.positive_viral_species),
        baseline_leaderboard=read_table(args.baseline_leaderboard),
    )
    save_report_figures(figures, args.out_dir)


if __name__ == "__main__":
    main()
