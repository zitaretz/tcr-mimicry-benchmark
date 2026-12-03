"""Cluster Deng/Vilar sample-level LS-viral beta-group profiles."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import (
    build_deng_specificity_profile_cluster_summary,
    build_deng_specificity_profile_clusters,
)
from tcrmimicry.figures import (
    plot_deng_specificity_profile_clusters,
    save_deng_specificity_profile_cluster_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--profile-matrix",
        type=Path,
        default=Path("results/tables/deng_specificity_profile_matrix.tsv"),
        help="One-row-per-sample-per-beta-group Deng LS-viral specificity scores.",
    )
    parser.add_argument(
        "--clusters",
        type=int,
        default=6,
        help="Number of non-empty LS-viral specificity clusters to form.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_specificity_profile_clusters.tsv"),
        help="Output TSV path for sample-level profile clusters.",
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path("results/tables/deng_specificity_profile_cluster_summary.tsv"),
        help="Output TSV path for profile cluster cohort summaries.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_specificity_profile_clusters.png"),
        help="Output PNG path for profile cluster cohort summaries.",
    )
    args = parser.parse_args()

    clusters = build_deng_specificity_profile_clusters(
        read_table(args.profile_matrix),
        n_clusters=args.clusters,
    )
    summary = build_deng_specificity_profile_cluster_summary(clusters)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    clusters.to_csv(args.out, sep="\t", index=False)
    summary.to_csv(args.summary_out, sep="\t", index=False)

    figure = plot_deng_specificity_profile_clusters(summary)
    save_deng_specificity_profile_cluster_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
