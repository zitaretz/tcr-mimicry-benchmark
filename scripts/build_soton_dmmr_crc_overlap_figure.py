"""Build a PNG figure for SOTON dMMR CRC recurrent LS beta-chain hits."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    SOTON_DMMR_CRC_OVERLAP_FIGURE_OUTPUT,
    plot_soton_dmmr_crc_overlap,
    save_soton_dmmr_crc_overlap_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--overlap",
        type=Path,
        default=Path("results/tables/soton_dmmr_crc_ls_viral_overlap.tsv"),
        help="Sample-level SOTON exact recurrent LS beta-chain overlap TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/figures"),
        help="Directory for PNG figures.",
    )
    args = parser.parse_args()

    figure = plot_soton_dmmr_crc_overlap(read_table(args.overlap))
    save_soton_dmmr_crc_overlap_figure(
        figure,
        args.out_dir / SOTON_DMMR_CRC_OVERLAP_FIGURE_OUTPUT,
    )


if __name__ == "__main__":
    main()
