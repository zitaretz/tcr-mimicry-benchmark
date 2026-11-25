"""Build PNG figures for the LS-vs-viral candidate shortlist."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import build_candidate_figures, save_candidate_figures
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--candidate-shortlist",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_shortlist.tsv"),
        help="Triaged LS-vs-viral candidate shortlist TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/figures"),
        help="Directory for PNG figures.",
    )
    args = parser.parse_args()

    figures = build_candidate_figures(
        candidate_shortlist=read_table(args.candidate_shortlist),
    )
    save_candidate_figures(figures, args.out_dir)


if __name__ == "__main__":
    main()
