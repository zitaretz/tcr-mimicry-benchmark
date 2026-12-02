"""Build Deng/Vilar sample-level LS-viral specificity matrices."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import (
    build_deng_specificity_cohort_summary,
    build_deng_specificity_epitope_matrix,
    build_deng_specificity_profile_matrix,
    build_deng_specificity_sample_summary,
)
from tcrmimicry.figures import (
    plot_deng_specificity_epitope_heatmap,
    save_deng_specificity_heatmap_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--matches",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_hla_matches.tsv"),
        help="Exact LS beta matches with donor HLA flags.",
    )
    parser.add_argument(
        "--burden",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_hla_compatible_burden.tsv"),
        help="HLA-compatible per-sample Deng/Vilar beta burdens.",
    )
    parser.add_argument(
        "--beta-groups",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_hla_beta_group_summary.tsv"),
        help="HLA-compatible recurrent LS beta-group summaries.",
    )
    parser.add_argument(
        "--rarefaction-depth",
        type=int,
        default=8_000,
        help="Productive beta rows to use for rarefied expected hit counts.",
    )
    parser.add_argument(
        "--profile-out",
        type=Path,
        default=Path("results/tables/deng_specificity_profile_matrix.tsv"),
        help="Output TSV path for the sample-by-beta-group specificity matrix.",
    )
    parser.add_argument(
        "--epitope-out",
        type=Path,
        default=Path("results/tables/deng_specificity_epitope_matrix.tsv"),
        help="Output TSV path for the sample-by-epitope specificity matrix.",
    )
    parser.add_argument(
        "--sample-out",
        type=Path,
        default=Path("results/tables/deng_specificity_sample_summary.tsv"),
        help="Output TSV path for one-row-per-sample specificity scores.",
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path("results/tables/deng_specificity_cohort_summary.tsv"),
        help="Output TSV path for cohort/material specificity summaries.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_specificity_epitope_heatmap.png"),
        help="Output PNG path for the rarefied specificity heatmap.",
    )
    args = parser.parse_args()

    profile_matrix = build_deng_specificity_profile_matrix(
        matches=read_table(args.matches),
        burden=read_table(args.burden),
        beta_group_summary=read_table(args.beta_groups),
        rarefaction_depth=args.rarefaction_depth,
    )
    epitope_matrix = build_deng_specificity_epitope_matrix(profile_matrix)
    sample_summary = build_deng_specificity_sample_summary(epitope_matrix)
    cohort_summary = build_deng_specificity_cohort_summary(sample_summary)

    args.profile_out.parent.mkdir(parents=True, exist_ok=True)
    args.epitope_out.parent.mkdir(parents=True, exist_ok=True)
    args.sample_out.parent.mkdir(parents=True, exist_ok=True)
    args.summary_out.parent.mkdir(parents=True, exist_ok=True)

    profile_matrix.to_csv(args.profile_out, sep="\t", index=False)
    epitope_matrix.to_csv(args.epitope_out, sep="\t", index=False)
    sample_summary.to_csv(args.sample_out, sep="\t", index=False)
    cohort_summary.to_csv(args.summary_out, sep="\t", index=False)

    figure = plot_deng_specificity_epitope_heatmap(epitope_matrix)
    save_deng_specificity_heatmap_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
