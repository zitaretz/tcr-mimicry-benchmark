"""Score peptide similarity for LS-vs-viral exact TCR overlaps."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.matches import build_ls_viral_peptide_similarity


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--exact-matches",
        type=Path,
        default=Path("data/processed/ls_viral_exact_matches.tsv"),
        help="Exact LS-vs-viral TCR overlap table.",
    )
    parser.add_argument(
        "--ls-epitopes",
        type=Path,
        default=Path("data/processed/ls_epitopes.tsv"),
        help="Normalized LS epitope table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/ls_viral_peptide_similarity.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    similarities = build_ls_viral_peptide_similarity(
        read_table(args.exact_matches),
        read_table(args.ls_epitopes),
    )
    similarities.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
