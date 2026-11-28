"""Scan recurrent LS clonotypes for exact and close viral CDR3-beta neighbors."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.matches import build_ls_recurrent_viral_neighbors


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--recurrent-clonotypes",
        type=Path,
        default=Path("data/processed/ls_tcr_clonotypes.tsv"),
        help="Normalized recurrent LS clonotype table.",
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
        help="Normalized LS epitope table with HLA and peptide assignments.",
    )
    parser.add_argument(
        "--max-cdr3b-edit-distance",
        type=int,
        default=2,
        help="Maximum HLA-matched CDR3-beta edit distance to keep.",
    )
    parser.add_argument(
        "--neighbors-per-clonotype",
        type=int,
        default=25,
        help="Maximum viral neighbors to keep for each recurrent LS clonotype.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/ls_recurrent_viral_neighbors.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    neighbors = build_ls_recurrent_viral_neighbors(
        recurrent_clonotypes=read_table(args.recurrent_clonotypes),
        viral_tcrs=read_table(args.viral_tcrs),
        ls_epitopes=read_table(args.ls_epitopes),
        max_cdr3b_edit_distance=args.max_cdr3b_edit_distance,
        neighbors_per_clonotype=args.neighbors_per_clonotype,
    )
    neighbors.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
