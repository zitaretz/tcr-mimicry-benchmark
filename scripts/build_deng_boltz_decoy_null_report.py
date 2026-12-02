"""Build a readable report for the Deng Boltz wrong-pMHC decoy null."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import render_boltz_decoy_null_markdown
from tcrmimicry.structures import (
    plot_boltz_decoy_null,
    save_boltz_decoy_null_figure,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--decoy-null",
        type=Path,
        default=Path("results/tables/deng_boltz_decoy_null.tsv"),
        help="Deng observed-vs-decoy Boltz null TSV.",
    )
    parser.add_argument(
        "--out-figure",
        type=Path,
        default=Path("results/figures/deng_boltz_decoy_null.png"),
        help="Output Deng observed-vs-decoy null PNG.",
    )
    parser.add_argument(
        "--out-report",
        type=Path,
        default=Path("results/reports/deng_boltz_decoy_null.md"),
        help="Output Deng observed-vs-decoy null Markdown report.",
    )
    args = parser.parse_args()

    decoy_null = read_table(args.decoy_null)
    figure = plot_boltz_decoy_null(decoy_null)
    save_boltz_decoy_null_figure(figure, args.out_figure)

    args.out_report.parent.mkdir(parents=True, exist_ok=True)
    args.out_report.write_text(
        render_boltz_decoy_null_markdown(
            decoy_null,
            title="Deng-supported Boltz decoy null",
            figure_path="../figures/deng_boltz_decoy_null.png",
        ),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
