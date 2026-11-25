"""Build compact LS-vs-viral nearest-neighbor report tables."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import build_neighbor_report

OUTPUTS = {
    "top_neighbors": "ls_viral_neighbor_top_hits.tsv",
    "clone_summary": "ls_viral_neighbor_clone_summary.tsv",
    "viral_species_summary": "ls_viral_neighbor_viral_species_summary.tsv",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--neighbors",
        type=Path,
        default=Path("data/processed/ls_viral_neighbors.tsv"),
        help="LS-vs-viral nearest-neighbor TSV.",
    )
    parser.add_argument(
        "--top-n-per-clone",
        type=int,
        default=3,
        help="Nearest viral TCR neighbors to keep for each LS TCR.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/tables"),
        help="Directory for neighbor report TSVs.",
    )
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    report = build_neighbor_report(
        read_table(args.neighbors),
        top_n_per_clone=args.top_n_per_clone,
    )

    for name, filename in OUTPUTS.items():
        report[name].to_csv(args.out_dir / filename, sep="\t", index=False)


if __name__ == "__main__":
    main()
