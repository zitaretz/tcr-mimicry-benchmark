"""Build clinical summaries for broad recurrent LS viral-neighbor hits."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import (
    build_recurrent_viral_feature_enrichment,
    build_recurrent_viral_neighbor_clinical_summary,
)
from tcrmimicry.figures import (
    plot_recurrent_viral_feature_enrichment,
    save_recurrent_viral_feature_enrichment_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import render_recurrent_viral_neighbor_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--recurrent-clonotypes",
        type=Path,
        default=Path("data/processed/ls_tcr_clonotypes.tsv"),
        help="Normalized recurrent LS clonotype table.",
    )
    parser.add_argument(
        "--recurrent-neighbors",
        type=Path,
        default=Path("data/processed/ls_recurrent_viral_neighbors.tsv"),
        help="Exact and close recurrent LS-vs-viral neighbor TSV.",
    )
    parser.add_argument(
        "--ls-epitopes",
        type=Path,
        default=Path("data/processed/ls_epitopes.tsv"),
        help="Normalized LS epitope table with HLA assignments.",
    )
    parser.add_argument(
        "--clinical-summary-out",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_neighbor_clinical_summary.tsv"),
        help="Output TSV path for per-clonotype clinical neighbor status.",
    )
    parser.add_argument(
        "--feature-enrichment-out",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_feature_enrichment.tsv"),
        help="Output TSV path for viral-neighbor clinical feature enrichment.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/ls_recurrent_viral_feature_enrichment.png"),
        help="Output PNG path for viral-neighbor clinical feature enrichment.",
    )
    parser.add_argument(
        "--report-out",
        type=Path,
        default=Path("results/reports/ls_recurrent_viral_neighbor_report.md"),
        help="Output Markdown report path.",
    )
    args = parser.parse_args()

    clinical_summary = build_recurrent_viral_neighbor_clinical_summary(
        recurrent_clonotypes=read_table(args.recurrent_clonotypes),
        recurrent_viral_neighbors=read_table(args.recurrent_neighbors),
        ls_epitopes=read_table(args.ls_epitopes),
    )
    feature_enrichment = build_recurrent_viral_feature_enrichment(clinical_summary)

    args.clinical_summary_out.parent.mkdir(parents=True, exist_ok=True)
    args.feature_enrichment_out.parent.mkdir(parents=True, exist_ok=True)
    clinical_summary.to_csv(args.clinical_summary_out, sep="\t", index=False)
    feature_enrichment.to_csv(args.feature_enrichment_out, sep="\t", index=False)

    figure = plot_recurrent_viral_feature_enrichment(feature_enrichment)
    save_recurrent_viral_feature_enrichment_figure(figure, args.figure_out)

    args.report_out.parent.mkdir(parents=True, exist_ok=True)
    args.report_out.write_text(
        render_recurrent_viral_neighbor_markdown(
            clinical_summary,
            feature_enrichment,
        )
    )


if __name__ == "__main__":
    main()
