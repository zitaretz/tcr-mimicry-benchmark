"""Build a readable Markdown report for LS-vs-viral candidates."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import render_candidate_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--candidate-report",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_report.tsv"),
        help="Compact LS-vs-viral candidate report TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/reports/ls_viral_candidate_report.md"),
        help="Output Markdown report path.",
    )
    parser.add_argument(
        "--max-rows",
        type=int,
        default=10,
        help="Maximum candidate rows to show in the top-candidates table.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    markdown = render_candidate_markdown(
        read_table(args.candidate_report),
        max_rows=args.max_rows,
    )
    args.out.write_text(markdown, encoding="utf-8")


if __name__ == "__main__":
    main()
