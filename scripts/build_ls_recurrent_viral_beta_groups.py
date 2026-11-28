"""Collapse the broad recurrent LS viral-neighbor scan to TCR-beta groups."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import (
    build_recurrent_viral_beta_group_summary,
    build_recurrent_viral_feature_enrichment,
    build_recurrent_viral_stratified_null,
)
from tcrmimicry.figures import (
    plot_recurrent_viral_stratified_null,
    save_recurrent_viral_stratified_null_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import render_recurrent_viral_beta_group_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--clinical-summary",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_neighbor_clinical_summary.tsv"),
        help="Per-row broad recurrent viral-neighbor clinical summary TSV.",
    )
    parser.add_argument(
        "--permutation-count",
        type=int,
        default=1000,
        help="Number of HLA, length, and publicness-stratified shuffles.",
    )
    parser.add_argument(
        "--random-state",
        type=int,
        default=13,
        help="Seed for deterministic stratified shuffles.",
    )
    parser.add_argument(
        "--group-out",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_beta_group_summary.tsv"),
        help="Output TSV path for epitope-specific beta-group rows.",
    )
    parser.add_argument(
        "--feature-enrichment-out",
        type=Path,
        default=Path(
            "results/tables/ls_recurrent_viral_beta_group_feature_enrichment.tsv"
        ),
        help="Output TSV path for beta-group feature enrichment.",
    )
    parser.add_argument(
        "--stratified-null-out",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_beta_group_stratified_null.tsv"),
        help="Output TSV path for the beta-group matched null.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/ls_recurrent_viral_beta_group_stratified_null.png"),
        help="Output PNG path for the beta-group matched null.",
    )
    parser.add_argument(
        "--report-out",
        type=Path,
        default=Path("results/reports/ls_recurrent_viral_beta_group_report.md"),
        help="Output Markdown report path.",
    )
    args = parser.parse_args()

    groups = build_recurrent_viral_beta_group_summary(
        read_table(args.clinical_summary)
    )
    feature_enrichment = build_recurrent_viral_feature_enrichment(groups)
    stratified_null = build_recurrent_viral_stratified_null(
        recurrent_viral_clinical_summary=groups,
        permutation_count=args.permutation_count,
        random_state=args.random_state,
    )

    args.group_out.parent.mkdir(parents=True, exist_ok=True)
    args.feature_enrichment_out.parent.mkdir(parents=True, exist_ok=True)
    args.stratified_null_out.parent.mkdir(parents=True, exist_ok=True)
    groups.to_csv(args.group_out, sep="\t", index=False)
    feature_enrichment.to_csv(args.feature_enrichment_out, sep="\t", index=False)
    stratified_null.to_csv(args.stratified_null_out, sep="\t", index=False)

    figure = plot_recurrent_viral_stratified_null(
        stratified_null,
        title="Beta-group signal after HLA, length, and publicness matching",
        observed_label="observed viral-neighbor beta groups",
        xlabel="Fraction among exact/near viral-neighbor beta groups",
    )
    save_recurrent_viral_stratified_null_figure(figure, args.figure_out)

    args.report_out.parent.mkdir(parents=True, exist_ok=True)
    args.report_out.write_text(
        render_recurrent_viral_beta_group_markdown(
            beta_groups=groups,
            feature_enrichment=feature_enrichment,
            stratified_null=stratified_null,
        )
    )


if __name__ == "__main__":
    main()
