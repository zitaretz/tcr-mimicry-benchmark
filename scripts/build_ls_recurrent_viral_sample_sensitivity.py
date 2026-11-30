"""Rerun the recurrent LS beta-group null after withholding samples."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import (
    build_recurrent_viral_beta_group_summary,
    build_recurrent_viral_feature_support,
    build_recurrent_viral_sample_sensitivity,
)
from tcrmimicry.figures import (
    plot_recurrent_viral_sample_sensitivity,
    save_recurrent_viral_sample_sensitivity_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import render_recurrent_viral_sample_sensitivity_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--clinical-summary",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_neighbor_clinical_summary.tsv"),
        help="Per-row broad recurrent viral-neighbor clinical summary TSV.",
    )
    parser.add_argument(
        "--row-null",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_stratified_null.tsv"),
        help="Row-level broad recurrent viral-neighbor matched-null TSV.",
    )
    parser.add_argument(
        "--beta-group-null",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_beta_group_stratified_null.tsv"),
        help="Beta-group broad recurrent viral-neighbor matched-null TSV.",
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
        "--max-withheld-samples",
        type=int,
        default=12,
        help="Number of viral-neighbor-rich discovery samples to withhold.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_sample_sensitivity.tsv"),
        help="Output TSV path for sample sensitivity rows.",
    )
    parser.add_argument(
        "--support-out",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_feature_support.tsv"),
        help="Output TSV path for clinical-feature support rows.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/ls_recurrent_viral_sample_sensitivity.png"),
        help="Output PNG path for sample sensitivity.",
    )
    parser.add_argument(
        "--report-out",
        type=Path,
        default=Path("results/reports/ls_recurrent_viral_sample_sensitivity.md"),
        help="Output Markdown report path.",
    )
    args = parser.parse_args()

    clinical_summary = read_table(args.clinical_summary)
    beta_group_summary = build_recurrent_viral_beta_group_summary(clinical_summary)
    sensitivity = build_recurrent_viral_sample_sensitivity(
        recurrent_viral_clinical_summary=clinical_summary,
        max_withheld_samples=args.max_withheld_samples,
        permutation_count=args.permutation_count,
        random_state=args.random_state,
    )
    feature_support = build_recurrent_viral_feature_support(
        row_summary=clinical_summary,
        row_null=read_table(args.row_null),
        beta_group_summary=beta_group_summary,
        beta_group_null=read_table(args.beta_group_null),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    sensitivity.to_csv(args.out, sep="\t", index=False)
    feature_support.to_csv(args.support_out, sep="\t", index=False)

    figure = plot_recurrent_viral_sample_sensitivity(sensitivity)
    save_recurrent_viral_sample_sensitivity_figure(figure, args.figure_out)

    args.report_out.parent.mkdir(parents=True, exist_ok=True)
    args.report_out.write_text(
        render_recurrent_viral_sample_sensitivity_markdown(
            sensitivity,
            feature_support,
        )
    )


if __name__ == "__main__":
    main()
