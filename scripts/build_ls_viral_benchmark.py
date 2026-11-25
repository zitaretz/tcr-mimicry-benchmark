"""Build a labeled LS-vs-viral benchmark table."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.matches import build_ls_viral_benchmark


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--positive-matches",
        type=Path,
        default=Path("data/processed/ls_viral_peptide_similarity.tsv"),
        help="Exact LS-vs-viral TCR reuse hits with peptide scores.",
    )
    parser.add_argument(
        "--negative-controls",
        type=Path,
        default=Path("data/processed/ls_viral_negative_controls.tsv"),
        help="HLA-matched viral controls.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/ls_viral_benchmark.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    benchmark = build_ls_viral_benchmark(
        read_table(args.positive_matches),
        read_table(args.negative_controls),
    )
    benchmark.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
