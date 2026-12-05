"""Summarize and visualize RCC vaccine-expanded viral beta-neighbor hits."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    plot_rcc_vaccine_viral_beta_summary,
    save_rcc_vaccine_viral_beta_summary_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_rcc_vaccine_viral_beta_chain_summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--expanded-tcrs",
        type=Path,
        default=Path("results/tables/rcc_vaccine_expanded_tcrs.tsv"),
        help="Normalized Braun 2025 RCC DTH beta-chain clonotypes.",
    )
    parser.add_argument(
        "--viral-neighbors",
        type=Path,
        default=Path("results/tables/rcc_vaccine_viral_beta_neighbors.tsv"),
        help="RCC vaccine-expanded viral beta-neighbor table.",
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path("results/tables/rcc_vaccine_viral_beta_chain_summary.tsv"),
        help="Output TSV path for one row per RCC beta chain.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/rcc_vaccine_viral_beta_summary.png"),
        help="Output PNG path for the patient and phenotype summary plot.",
    )
    args = parser.parse_args()

    summary = build_rcc_vaccine_viral_beta_chain_summary(
        expanded_tcrs=read_table(args.expanded_tcrs),
        viral_neighbors=read_table(args.viral_neighbors),
    )

    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.summary_out, sep="\t", index=False)

    figure = plot_rcc_vaccine_viral_beta_summary(summary)
    save_rcc_vaccine_viral_beta_summary_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
