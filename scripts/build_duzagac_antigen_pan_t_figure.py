"""Plot Duzagac antigen-specific versus matched pan-T enrichment."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    DUZAGAC_ANTIGEN_PAN_T_FIGURE_OUTPUT,
    plot_duzagac_antigen_pan_t_enrichment,
    save_duzagac_antigen_pan_t_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--enrichment",
        type=Path,
        default=Path("results/tables/duzagac_antigen_pan_t_enrichment.tsv"),
        help="Duzagac antigen-specific versus pan-T enrichment TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/figures") / DUZAGAC_ANTIGEN_PAN_T_FIGURE_OUTPUT,
        help="Output PNG path.",
    )
    args = parser.parse_args()

    figure = plot_duzagac_antigen_pan_t_enrichment(read_table(args.enrichment))
    save_duzagac_antigen_pan_t_figure(figure, args.out)


if __name__ == "__main__":
    main()
