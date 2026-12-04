"""Build a readable Markdown report for Duzagac single-cell LS mimicry."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import render_duzagac_single_cell_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--antigen-status",
        type=Path,
        default=Path("results/tables/duzagac_antigen_pan_t_status_summary.tsv"),
        help="Duzagac LS-status antigen-vs-pan-T summary TSV.",
    )
    parser.add_argument(
        "--antigen-enrichment",
        type=Path,
        default=Path("results/tables/duzagac_antigen_pan_t_enrichment.tsv"),
        help="Duzagac antigen-specific versus pan-T enrichment TSV.",
    )
    parser.add_argument(
        "--state-enrichment",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_clonotype_state_enrichment.tsv"),
        help="Duzagac clonotype-count state enrichment TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/reports/duzagac_single_cell_mimicry_report.md"),
        help="Output Markdown report path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        render_duzagac_single_cell_markdown(
            antigen_status_summary=read_table(args.antigen_status),
            antigen_enrichment=read_table(args.antigen_enrichment),
            clonotype_state_enrichment=read_table(args.state_enrichment),
        ),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
