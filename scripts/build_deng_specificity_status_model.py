"""Test Deng/Vilar cohort-status differences in sample-level LS-viral signal."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import build_deng_specificity_status_model
from tcrmimicry.figures import (
    plot_deng_specificity_status_model,
    save_deng_specificity_status_model_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sample-summary",
        type=Path,
        default=Path("results/tables/deng_specificity_sample_summary.tsv"),
        help="One-row-per-sample Deng LS-viral specificity scores.",
    )
    parser.add_argument(
        "--permutations",
        type=int,
        default=5_000,
        help="Number of material-stratified label permutations.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=13,
        help="Random seed for material-stratified label permutations.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_specificity_status_model.tsv"),
        help="Output TSV path for material-adjusted status contrasts.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_specificity_status_model.png"),
        help="Output PNG path for material-adjusted status contrasts.",
    )
    args = parser.parse_args()

    model = build_deng_specificity_status_model(
        read_table(args.sample_summary),
        permutations=args.permutations,
        seed=args.seed,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    model.to_csv(args.out, sep="\t", index=False)

    figure = plot_deng_specificity_status_model(model)
    save_deng_specificity_status_model_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
