"""Build clone-level Boltz wrong-pMHC decoy summaries with LS clinical context."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import build_structure_decoy_clone_clinical_context
from tcrmimicry.figures import (
    plot_structure_decoy_clone_clinical_context,
    save_structure_decoy_clone_clinical_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import render_structure_decoy_clone_clinical_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--clinical-clone-summary",
        type=Path,
        default=Path("results/tables/ls_viral_clinical_clone_summary.tsv"),
        help="Clone-level LS-vs-viral clinical summary TSV.",
    )
    parser.add_argument(
        "--decoy-clinical-context",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_clinical_context.tsv"),
        help="Candidate-level Boltz decoy plus clinical context TSV.",
    )
    parser.add_argument(
        "--out-table",
        type=Path,
        default=Path(
            "results/tables/ls_viral_boltz_decoy_clone_clinical_context.tsv"
        ),
        help="Output clone-level Boltz decoy plus clinical context TSV.",
    )
    parser.add_argument(
        "--out-figure",
        type=Path,
        default=Path(
            "results/figures/ls_viral_boltz_decoy_clone_clinical_context.png"
        ),
        help="Output clone-level Boltz decoy plus clinical context PNG.",
    )
    parser.add_argument(
        "--out-report",
        type=Path,
        default=Path(
            "results/reports/ls_viral_boltz_decoy_clone_clinical_context.md"
        ),
        help="Output clone-level Boltz decoy plus clinical context Markdown report.",
    )
    args = parser.parse_args()

    context = build_structure_decoy_clone_clinical_context(
        clinical_clone_summary=read_table(args.clinical_clone_summary),
        structure_decoy_clinical_context=read_table(args.decoy_clinical_context),
    )

    args.out_table.parent.mkdir(parents=True, exist_ok=True)
    context.to_csv(args.out_table, sep="\t", index=False)

    if not context.empty:
        figure = plot_structure_decoy_clone_clinical_context(context)
        save_structure_decoy_clone_clinical_figure(figure, args.out_figure)

    args.out_report.parent.mkdir(parents=True, exist_ok=True)
    args.out_report.write_text(
        render_structure_decoy_clone_clinical_markdown(context),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
