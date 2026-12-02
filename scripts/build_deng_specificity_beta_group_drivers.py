"""Rank exact Deng/Vilar beta-group drivers of cohort-status differences."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import build_deng_specificity_beta_group_status_drivers
from tcrmimicry.figures import (
    plot_deng_specificity_beta_group_drivers,
    save_deng_specificity_beta_group_driver_figure,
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
        "--out",
        type=Path,
        default=Path("results/tables/deng_specificity_beta_group_drivers.tsv"),
        help="Output TSV path for exact beta-group status drivers.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_specificity_beta_group_drivers.png"),
        help="Output PNG path for exact beta-group status drivers.",
    )
    args = parser.parse_args()

    drivers = build_deng_specificity_beta_group_status_drivers(
        read_table(args.profile_matrix)
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    drivers.to_csv(args.out, sep="\t", index=False)

    figure = plot_deng_specificity_beta_group_drivers(drivers)
    save_deng_specificity_beta_group_driver_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
