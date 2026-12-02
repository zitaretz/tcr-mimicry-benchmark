"""Summarize the Deng RNF43 native and cross-docked Boltz results."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    plot_deng_boltz_decision_summary,
    save_deng_boltz_decision_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import (
    build_deng_boltz_decision_summary,
    render_deng_boltz_cross_dock_markdown,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--native-overlap",
        type=Path,
        default=Path("results/tables/deng_boltz_append_contact_overlap.tsv"),
        help="Native Deng LS-vs-viral contact-overlap TSV.",
    )
    parser.add_argument(
        "--cross-dock-summary",
        type=Path,
        default=Path("results/tables/deng_boltz_cross_dock_contact_summary.tsv"),
        help="Deng reciprocal cross-dock contact-preservation TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_boltz_decision_summary.tsv"),
        help="Output Deng Boltz decision summary TSV.",
    )
    parser.add_argument(
        "--out-figure",
        type=Path,
        default=Path("results/figures/deng_boltz_decision_summary.png"),
        help="Output Deng Boltz decision summary PNG.",
    )
    parser.add_argument(
        "--out-report",
        type=Path,
        default=Path("results/reports/deng_boltz_cross_dock_summary.md"),
        help="Output Deng Boltz decision summary Markdown report.",
    )
    args = parser.parse_args()

    decision = build_deng_boltz_decision_summary(
        read_table(args.native_overlap),
        read_table(args.cross_dock_summary),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    decision.to_csv(args.out, sep="\t", index=False)

    if not decision.empty:
        figure = plot_deng_boltz_decision_summary(decision)
        save_deng_boltz_decision_figure(figure, args.out_figure)

    args.out_report.parent.mkdir(parents=True, exist_ok=True)
    args.out_report.write_text(
        render_deng_boltz_cross_dock_markdown(decision),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
