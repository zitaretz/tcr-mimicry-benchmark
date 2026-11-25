"""Build PNG figures for LS-vs-viral nearest-neighbor reports."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import build_neighbor_figures, save_neighbor_figures
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--neighbor-clone-summary",
        type=Path,
        default=Path("results/tables/ls_viral_neighbor_clone_summary.tsv"),
        help="Per-clone nearest-neighbor report TSV.",
    )
    parser.add_argument(
        "--neighbor-viral-species",
        type=Path,
        default=Path("results/tables/ls_viral_neighbor_viral_species_summary.tsv"),
        help="Per-viral-species nearest-neighbor report TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/figures"),
        help="Directory for PNG figures.",
    )
    args = parser.parse_args()

    figures = build_neighbor_figures(
        neighbor_clone_summary=read_table(args.neighbor_clone_summary),
        neighbor_viral_species_summary=read_table(args.neighbor_viral_species),
    )
    save_neighbor_figures(figures, args.out_dir)


if __name__ == "__main__":
    main()
