"""Plot Duzagac antigen beta-group driver Seurat states."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_FIGURE_OUTPUT,
    plot_duzagac_antigen_beta_group_driver_states,
    save_duzagac_antigen_beta_group_driver_state_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--driver-states",
        type=Path,
        default=Path("results/tables/duzagac_antigen_beta_group_driver_states.tsv"),
        help="Duzagac antigen beta-group driver state TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/figures")
        / DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_FIGURE_OUTPUT,
        help="Output PNG path.",
    )
    args = parser.parse_args()

    figure = plot_duzagac_antigen_beta_group_driver_states(
        read_table(args.driver_states),
    )
    save_duzagac_antigen_beta_group_driver_state_figure(figure, args.out)


if __name__ == "__main__":
    main()
