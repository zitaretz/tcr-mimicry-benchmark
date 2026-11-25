"""Build a numeric feature table for the labeled LS-vs-viral benchmark."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.features import build_benchmark_features
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--benchmark",
        type=Path,
        default=Path("data/processed/ls_viral_benchmark.tsv"),
        help="Labeled LS-vs-viral benchmark table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/ls_viral_benchmark_features.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    features = build_benchmark_features(read_table(args.benchmark))
    features.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
