"""Build a readable Markdown report for LS-vs-viral clinical overlap."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import render_clinical_overlap_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--candidate-clinical-overlap",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_clinical_overlap.tsv"),
        help="Candidate-level LS-vs-viral clinical overlap TSV.",
    )
    parser.add_argument(
        "--clinical-clone-summary",
        type=Path,
        default=Path("results/tables/ls_viral_clinical_clone_summary.tsv"),
        help="Per-clone LS-vs-viral clinical overlap TSV.",
    )
    parser.add_argument(
        "--clinical-group-summary",
        type=Path,
        default=Path("results/tables/ls_viral_clinical_group_summary.tsv"),
        help="Grouped LS-vs-viral clinical overlap TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/reports/ls_viral_clinical_overlap.md"),
        help="Output Markdown report path.",
    )
    parser.add_argument(
        "--max-rows",
        type=int,
        default=10,
        help="Maximum candidate rows to show in the top-candidates table.",
    )
    args = parser.parse_args()

    markdown = render_clinical_overlap_markdown(
        candidate_clinical_overlap=read_table(args.candidate_clinical_overlap),
        clinical_clone_summary=read_table(args.clinical_clone_summary),
        clinical_group_summary=read_table(args.clinical_group_summary),
        max_rows=args.max_rows,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(markdown, encoding="utf-8")


if __name__ == "__main__":
    main()
