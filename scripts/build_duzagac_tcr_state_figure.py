"""Plot Duzagac cell-level and clonotype-level state enrichment."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    DUZAGAC_STATE_ENRICHMENT_FIGURE_OUTPUT,
    plot_duzagac_state_enrichment,
    save_duzagac_state_enrichment_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--cell-enrichment",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_state_enrichment.tsv"),
        help="Cell-count state enrichment table.",
    )
    parser.add_argument(
        "--clonotype-enrichment",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_clonotype_state_enrichment.tsv"),
        help="Clonotype-count dominant-state enrichment table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/figures") / DUZAGAC_STATE_ENRICHMENT_FIGURE_OUTPUT,
        help="Output PNG path.",
    )
    args = parser.parse_args()

    figure = plot_duzagac_state_enrichment(
        cell_enrichment=read_table(args.cell_enrichment),
        clonotype_enrichment=read_table(args.clonotype_enrichment),
    )
    save_duzagac_state_enrichment_figure(figure, args.out)


if __name__ == "__main__":
    main()
