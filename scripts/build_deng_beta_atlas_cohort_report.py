"""Attach Deng/Vilar cohort metadata to exact beta-burden rows."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import (
    annotate_deng_beta_atlas_sample_burden,
    build_deng_beta_atlas_cohort_summary,
)
from tcrmimicry.figures import (
    plot_deng_beta_atlas_cohort_burden,
    save_deng_beta_atlas_cohort_burden_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--burden",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_sample_burden.tsv"),
        help="Deng/Vilar per-sample exact beta-burden TSV.",
    )
    parser.add_argument(
        "--metadata",
        type=Path,
        default=Path("data/processed/deng_sample_metadata.tsv"),
        help="Normalized Deng/Vilar Supplementary Data 12 metadata TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_sample_cohort_burden.tsv"),
        help="Output TSV path for metadata-annotated sample burden.",
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_cohort_summary.tsv"),
        help="Output TSV path for cohort-level summaries.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_beta_atlas_cohort_burden.png"),
        help="Output PNG path for the exact beta-burden cohort plot.",
    )
    args = parser.parse_args()

    annotated = annotate_deng_beta_atlas_sample_burden(
        read_table(args.burden),
        read_table(args.metadata),
    )
    summary = build_deng_beta_atlas_cohort_summary(annotated)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    annotated.to_csv(args.out, sep="\t", index=False)
    summary.to_csv(args.summary_out, sep="\t", index=False)

    figure = plot_deng_beta_atlas_cohort_burden(annotated)
    save_deng_beta_atlas_cohort_burden_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
