"""Plot Duzagac beta-driver state enrichment against well baselines."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_ENRICHMENT_FIGURE_OUTPUT,
    plot_duzagac_antigen_beta_group_driver_state_enrichment,
    save_duzagac_antigen_beta_group_driver_state_enrichment_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--enrichment",
        type=Path,
        default=Path(
            "results/tables/duzagac_antigen_beta_group_driver_state_enrichment.tsv"
        ),
        help="Duzagac antigen beta-group driver state enrichment TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/figures")
        / DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_ENRICHMENT_FIGURE_OUTPUT,
        help="Output PNG path.",
    )
    args = parser.parse_args()

    figure = plot_duzagac_antigen_beta_group_driver_state_enrichment(
        read_table(args.enrichment),
    )
    save_duzagac_antigen_beta_group_driver_state_enrichment_figure(figure, args.out)


if __name__ == "__main__":
    main()
