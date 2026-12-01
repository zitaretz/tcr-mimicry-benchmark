"""Summarize HLA-compatible Deng/Vilar beta hits by LS epitope."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import (
    build_deng_beta_atlas_hla_cohort_epitope_summary,
    build_deng_beta_atlas_hla_epitope_summary,
)
from tcrmimicry.figures import (
    plot_deng_beta_atlas_hla_epitope_summary,
    save_deng_beta_atlas_hla_epitope_summary_figure,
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
        help="Per-sample HLA-compatible Deng/Vilar beta burden.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_hla_epitope_summary.tsv"),
        help="Output TSV path for HLA-compatible epitope summaries.",
    )
    parser.add_argument(
        "--cohort-out",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_hla_cohort_epitope_summary.tsv"),
        help="Output TSV path for cohort-stratified epitope summaries.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_beta_atlas_hla_epitope_summary.png"),
        help="Output PNG path for the HLA-compatible epitope summary.",
    )
    args = parser.parse_args()

    matches = read_table(args.matches)
    burden = read_table(args.burden)
    epitope_summary = build_deng_beta_atlas_hla_epitope_summary(matches)
    cohort_summary = build_deng_beta_atlas_hla_cohort_epitope_summary(
        matches,
        burden,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.cohort_out.parent.mkdir(parents=True, exist_ok=True)
    epitope_summary.to_csv(args.out, sep="\t", index=False)
    cohort_summary.to_csv(args.cohort_out, sep="\t", index=False)

    figure = plot_deng_beta_atlas_hla_epitope_summary(
        epitope_summary,
        cohort_summary,
    )
    save_deng_beta_atlas_hla_epitope_summary_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
