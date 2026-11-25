"""Build a first-signal table for LS-vs-viral nearest neighbors."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.signals import build_neighbor_signal


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--neighbors",
        type=Path,
        default=Path("data/processed/ls_viral_neighbors.tsv"),
        help="LS-vs-viral nearest-neighbor TSV.",
    )
    parser.add_argument(
        "--benchmark-features",
        type=Path,
        default=Path("data/processed/ls_viral_benchmark_features.tsv"),
        help="Numeric LS-vs-viral benchmark feature TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_neighbor_signal.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    signal = build_neighbor_signal(
        read_table(args.neighbors),
        read_table(args.benchmark_features),
    )
    signal.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
