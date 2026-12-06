"""Render a Markdown report for the GSE164522 CRC background overlap."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import render_crc_gse164522_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--samples",
        type=Path,
        default=Path("results/tables/crc_gse164522_sample_summary.tsv"),
        help="GSE164522 sample-level paired-cell summary.",
    )
    parser.add_argument(
        "--overlap",
        type=Path,
        default=Path("results/tables/crc_gse164522_ls_viral_overlap.tsv"),
        help="Exact GSE164522 single-cell LS-viral overlap TSV.",
    )
    parser.add_argument(
        "--summary",
        type=Path,
        default=Path("results/tables/crc_gse164522_ls_viral_overlap_summary.tsv"),
        help="Beta-group GSE164522 overlap summary TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/reports/crc_gse164522_ls_viral_overlap.md"),
        help="Output Markdown report.",
    )
    args = parser.parse_args()

    markdown = render_crc_gse164522_markdown(
        sample_summary=read_table(args.samples),
        overlap=read_table(args.overlap),
        beta_group_summary=read_table(args.summary),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(markdown)


if __name__ == "__main__":
    main()
