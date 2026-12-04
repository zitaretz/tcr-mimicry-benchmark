"""Plot viral-like recurrent beta groups driving Duzagac antigen wells."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_FIGURE_OUTPUT,
    plot_duzagac_antigen_beta_group_drivers,
    save_duzagac_antigen_beta_group_driver_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--drivers",
        type=Path,
        default=Path("results/tables/duzagac_antigen_beta_group_drivers.tsv"),
        help="Duzagac antigen beta-group driver TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/figures")
        / DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_FIGURE_OUTPUT,
        help="Output PNG path.",
    )
    args = parser.parse_args()

    figure = plot_duzagac_antigen_beta_group_drivers(read_table(args.drivers))
    save_duzagac_antigen_beta_group_driver_figure(figure, args.out)


if __name__ == "__main__":
    main()
