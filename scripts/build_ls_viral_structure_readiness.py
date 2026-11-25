"""Build structure-readiness rows for LS-vs-viral candidates."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import build_structure_readiness


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--candidate-shortlist",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_shortlist.tsv"),
        help="Triaged LS-vs-viral candidate shortlist TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_structure_readiness.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    readiness = build_structure_readiness(read_table(args.candidate_shortlist))
    readiness.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
