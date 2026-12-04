"""Plot Duzagac antigen wells by viral-like beta-driver mode."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_FIGURE_OUTPUT,
    plot_duzagac_antigen_beta_group_well_modes,
    save_duzagac_antigen_beta_group_well_mode_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--well-modes",
        type=Path,
        default=Path("results/tables/duzagac_antigen_beta_group_well_modes.tsv"),
        help="Duzagac antigen beta-group well mode TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/figures")
        / DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_FIGURE_OUTPUT,
        help="Output PNG path.",
    )
    args = parser.parse_args()

    figure = plot_duzagac_antigen_beta_group_well_modes(read_table(args.well_modes))
    save_duzagac_antigen_beta_group_well_mode_figure(figure, args.out)


if __name__ == "__main__":
    main()
