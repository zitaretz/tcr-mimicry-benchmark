"""Rank TG4050 pMHC tags by exact public viral beta-chain reuse."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    plot_hnscc_tg4050_exact_viral_report,
    save_hnscc_tg4050_exact_viral_report_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_hnscc_tg4050_exact_viral_report


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--summary",
        type=Path,
        default=Path("results/tables/hnscc_tg4050_viral_beta_summary.tsv"),
        help="TG4050 per-antigen viral beta-chain summary table.",
    )
    parser.add_argument(
        "--report-out",
        type=Path,
        default=Path("results/tables/hnscc_tg4050_exact_viral_report.tsv"),
        help="Output TSV path for the TG4050 exact public viral beta report.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/hnscc_tg4050_exact_viral_report.png"),
        help="Output PNG path for the exact public viral beta report plot.",
    )
    args = parser.parse_args()

    report = build_hnscc_tg4050_exact_viral_report(read_table(args.summary))

    args.report_out.parent.mkdir(parents=True, exist_ok=True)
    report.to_csv(args.report_out, sep="\t", index=False)

    figure = plot_hnscc_tg4050_exact_viral_report(report)
    save_hnscc_tg4050_exact_viral_report_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
