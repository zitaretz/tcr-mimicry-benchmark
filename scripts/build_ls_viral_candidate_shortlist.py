"""Build a triaged LS-vs-viral candidate shortlist."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.signals import build_candidate_shortlist


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--neighbors",
        type=Path,
        default=Path("data/processed/ls_viral_neighbors.tsv"),
        help="LS-vs-viral nearest-neighbor TSV.",
    )
    parser.add_argument(
        "--exact-matches",
        type=Path,
        default=Path("data/processed/ls_viral_peptide_similarity.tsv"),
        help="Exact CDR3-beta reuse TSV with peptide similarity columns.",
    )
    parser.add_argument(
        "--neighbor-signal",
        type=Path,
        default=Path("results/tables/ls_viral_neighbor_signal.tsv"),
        help="Per-clone nearest-neighbor signal TSV.",
    )
    parser.add_argument(
        "--max-neighbor-rank",
        type=int,
        default=3,
        help="Maximum non-identical viral neighbor rank to consider.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_shortlist.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    shortlist = build_candidate_shortlist(
        read_table(args.neighbors),
        read_table(args.exact_matches),
        read_table(args.neighbor_signal),
        max_neighbor_rank=args.max_neighbor_rank,
    )
    shortlist.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
