"""Build a compact LS-vs-viral candidate report."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import build_candidate_report


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--candidate-shortlist",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_shortlist.tsv"),
        help="Triaged LS-vs-viral candidate shortlist TSV.",
    )
    parser.add_argument(
        "--structure-readiness",
        type=Path,
        default=Path("results/tables/ls_viral_structure_readiness.tsv"),
        help="LS-vs-viral candidate structure-readiness TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_report.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    report = build_candidate_report(
        candidate_shortlist=read_table(args.candidate_shortlist),
        structure_readiness=read_table(args.structure_readiness),
    )
    report.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
