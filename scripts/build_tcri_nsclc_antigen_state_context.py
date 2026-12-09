"""Build clone-normalized TCRi NSCLC MANA/Viral cell-state summaries."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    plot_tcri_nsclc_antigen_cell_type_context,
    save_tcri_nsclc_antigen_cell_type_context_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.tcri import (
    build_tcri_antigen_cell_type_composition,
    build_tcri_antigen_cell_type_response_summary,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--cell-context",
        type=Path,
        default=Path("data/processed/tcri_nsclc_figure4_cell_context.tsv"),
        help="TCRi Figure 4 antigen rows joined to H5AD cells.",
    )
    parser.add_argument(
        "--cell-type-composition-out",
        type=Path,
        default=Path("results/tables/tcri_nsclc_antigen_cell_type_composition.tsv"),
        help="Output TSV path for per-patient antigen cell-type composition.",
    )
    parser.add_argument(
        "--response-summary-out",
        type=Path,
        default=Path("results/tables/tcri_nsclc_antigen_cell_type_response_summary.tsv"),
        help="Output TSV path for response-level antigen cell-type summaries.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/tcri_nsclc_antigen_cell_type_context.png"),
        help="Output PNG path for the response-level antigen cell-type heatmap.",
    )
    args = parser.parse_args()

    composition = build_tcri_antigen_cell_type_composition(
        read_table(args.cell_context),
    )
    response_summary = build_tcri_antigen_cell_type_response_summary(composition)
    figure = plot_tcri_nsclc_antigen_cell_type_context(response_summary)

    args.cell_type_composition_out.parent.mkdir(parents=True, exist_ok=True)
    args.response_summary_out.parent.mkdir(parents=True, exist_ok=True)
    composition.to_csv(args.cell_type_composition_out, sep="\t", index=False)
    response_summary.to_csv(args.response_summary_out, sep="\t", index=False)
    save_tcri_nsclc_antigen_cell_type_context_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
