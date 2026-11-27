"""Build PNG figures for LS-vs-viral clinical overlap tables."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import build_clinical_figures, save_clinical_figures
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--clinical-clone-summary",
        type=Path,
        default=Path("results/tables/ls_viral_clinical_clone_summary.tsv"),
        help="Per-clone LS-vs-viral clinical overlap TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/figures"),
        help="Directory for PNG figures.",
    )
    args = parser.parse_args()

    figures = build_clinical_figures(
        clinical_clone_summary=read_table(args.clinical_clone_summary),
    )
    save_clinical_figures(figures, args.out_dir)


if __name__ == "__main__":
    main()
