"""Build clinical source-enrichment summaries for LS-vs-viral clone subsets."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import build_clinical_source_enrichment
from tcrmimicry.figures import (
    plot_clinical_source_enrichment,
    save_clinical_source_enrichment_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import render_clinical_source_enrichment_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--recurrent-clonotypes",
        type=Path,
        default=Path("data/processed/ls_tcr_clonotypes.tsv"),
        help="All recurrent LS TCR clonotypes TSV.",
    )
    parser.add_argument(
        "--clinical-clone-summary",
        type=Path,
        default=Path("results/tables/ls_viral_clinical_clone_summary.tsv"),
        help="Clone-level LS-vs-viral clinical summary TSV.",
    )
    parser.add_argument(
        "--decoy-clone-context",
        type=Path,
        default=Path(
            "results/tables/ls_viral_boltz_decoy_clone_clinical_context.tsv"
        ),
        help="Clone-level Boltz decoy plus clinical context TSV.",
    )
    parser.add_argument(
        "--out-table",
        type=Path,
        default=Path("results/tables/ls_viral_clinical_source_enrichment.tsv"),
        help="Output clinical source-enrichment TSV.",
    )
    parser.add_argument(
        "--out-figure",
        type=Path,
        default=Path("results/figures/ls_viral_clinical_source_enrichment.png"),
        help="Output clinical source-enrichment PNG.",
    )
    parser.add_argument(
        "--out-report",
        type=Path,
        default=Path("results/reports/ls_viral_clinical_source_enrichment.md"),
        help="Output clinical source-enrichment Markdown report.",
    )
    args = parser.parse_args()

    enrichment = build_clinical_source_enrichment(
        recurrent_clonotypes=read_table(args.recurrent_clonotypes),
        clinical_clone_summary=read_table(args.clinical_clone_summary),
        structure_decoy_clone_context=read_table(args.decoy_clone_context),
    )

    args.out_table.parent.mkdir(parents=True, exist_ok=True)
    enrichment.to_csv(args.out_table, sep="\t", index=False)

    if not enrichment.empty:
        figure = plot_clinical_source_enrichment(enrichment)
        save_clinical_source_enrichment_figure(figure, args.out_figure)

    args.out_report.parent.mkdir(parents=True, exist_ok=True)
    args.out_report.write_text(
        render_clinical_source_enrichment_markdown(enrichment),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
