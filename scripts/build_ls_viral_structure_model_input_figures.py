"""Build PNG figures for LS-vs-viral TCR-pMHC model inputs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    build_model_input_figures,
    save_model_input_figures,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model-input-summary",
        type=Path,
        default=Path("results/tables/ls_viral_structure_model_input_summary.tsv"),
        help="LS-vs-viral model input status summary TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/figures"),
        help="Directory for PNG figures.",
    )
    args = parser.parse_args()

    figures = build_model_input_figures(
        model_input_summary=read_table(args.model_input_summary),
    )
    save_model_input_figures(figures, args.out_dir)


if __name__ == "__main__":
    main()
