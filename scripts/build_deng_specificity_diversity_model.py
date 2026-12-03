"""Test Deng/Vilar sample-level LS-viral profile diversity by cohort status."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import (
    build_deng_specificity_diversity,
    build_deng_specificity_diversity_status_model,
)
from tcrmimicry.figures import (
    plot_deng_specificity_diversity_model,
    save_deng_specificity_diversity_model_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--profile-matrix",
        type=Path,
        default=Path("results/tables/deng_specificity_profile_matrix.tsv"),
        help="One-row-per-sample-per-beta-group Deng LS-viral specificity scores.",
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
        default=43,
        help="Random seed for material-stratified label permutations.",
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path("results/tables/deng_specificity_diversity.tsv"),
        help="Output TSV path for per-sample LS-viral diversity scores.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_specificity_diversity_model.tsv"),
        help="Output TSV path for material-adjusted diversity contrasts.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_specificity_diversity_model.png"),
        help="Output PNG path for material-adjusted diversity contrasts.",
    )
    args = parser.parse_args()

    diversity = build_deng_specificity_diversity(read_table(args.profile_matrix))
    model = build_deng_specificity_diversity_status_model(
        diversity,
        permutations=args.permutations,
        seed=args.seed,
    )

    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    diversity.to_csv(args.summary_out, sep="\t", index=False)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    model.to_csv(args.out, sep="\t", index=False)

    figure = plot_deng_specificity_diversity_model(model)
    save_deng_specificity_diversity_model_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
