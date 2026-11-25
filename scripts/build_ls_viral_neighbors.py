"""Build nearest HLA-matched LS-vs-viral CDR3-beta neighbors."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.matches import build_ls_viral_neighbors


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--ls-manifest",
        type=Path,
        default=Path("data/processed/ls_manifest.tsv"),
        help="Canonical LS validated TCR manifest.",
    )
    parser.add_argument(
        "--viral-tcrs",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Normalized viral TCR reference table.",
    )
    parser.add_argument(
        "--ls-epitopes",
        type=Path,
        default=Path("data/processed/ls_epitopes.tsv"),
        help="Normalized LS epitope table.",
    )
    parser.add_argument(
        "--neighbors-per-clone",
        type=int,
        default=25,
        help="Maximum HLA-matched viral TCR neighbors to keep for each LS TCR.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/ls_viral_neighbors.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    neighbors = build_ls_viral_neighbors(
        read_table(args.ls_manifest),
        read_table(args.viral_tcrs),
        read_table(args.ls_epitopes),
        neighbors_per_clone=args.neighbors_per_clone,
    )
    neighbors.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
