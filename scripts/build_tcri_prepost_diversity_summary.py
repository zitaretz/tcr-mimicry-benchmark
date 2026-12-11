"""Summarize paired ICB pre/post TCR diversity by response."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    plot_tcri_all_cell_rarefied_prepost,
    save_tcri_all_cell_rarefied_prepost_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.tcri import (
    build_tcri_all_cell_prepost_deltas,
    build_tcri_all_cell_rarefied_prepost_deltas,
    build_tcri_all_cell_rarefied_summary,
    summarize_tcri_all_cell_prepost_response,
    summarize_tcri_all_cell_rarefied_prepost_response,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--summary",
        type=Path,
        default=Path("results/tables/tcri_all_cell_public_viral_summary.tsv"),
        help="All-cell public-viral TCRi pre/post summary TSV.",
    )
    parser.add_argument(
        "--overlay",
        type=Path,
        default=Path("results/tables/tcri_all_cell_public_viral_overlay.tsv"),
        help="All-cell public-viral TCRi clone overlay TSV.",
    )
    parser.add_argument(
        "--rarefaction-depth",
        type=int,
        default=100,
        help="Cells to draw per patient/timepoint for rarefied richness.",
    )
    parser.add_argument(
        "--deltas-out",
        type=Path,
        default=Path("results/tables/tcri_all_cell_prepost_deltas.tsv"),
        help="Output TSV path for paired post-minus-pre patient deltas.",
    )
    parser.add_argument(
        "--response-out",
        type=Path,
        default=Path("results/tables/tcri_all_cell_prepost_response_summary.tsv"),
        help="Output TSV path for response-level paired delta medians.",
    )
    parser.add_argument(
        "--rarefied-summary-out",
        type=Path,
        default=Path("results/tables/tcri_all_cell_rarefied_summary.tsv"),
        help="Output TSV path for rarefied per-timepoint diversity.",
    )
    parser.add_argument(
        "--rarefied-deltas-out",
        type=Path,
        default=Path("results/tables/tcri_all_cell_rarefied_prepost_deltas.tsv"),
        help="Output TSV path for paired rarefied post-minus-pre patient deltas.",
    )
    parser.add_argument(
        "--rarefied-response-out",
        type=Path,
        default=Path(
            "results/tables/tcri_all_cell_rarefied_prepost_response_summary.tsv"
        ),
        help="Output TSV path for response-level rarefied paired delta medians.",
    )
    parser.add_argument(
        "--rarefied-figure-out",
        type=Path,
        default=Path("results/figures/tcri_all_cell_rarefied_prepost.png"),
        help="Output PNG path for rarefied paired pre/post deltas.",
    )
    args = parser.parse_args()

    deltas = build_tcri_all_cell_prepost_deltas(read_table(args.summary))
    response = summarize_tcri_all_cell_prepost_response(deltas)
    rarefied = build_tcri_all_cell_rarefied_summary(
        read_table(args.overlay),
        rarefaction_depth=args.rarefaction_depth,
    )
    rarefied_deltas = build_tcri_all_cell_rarefied_prepost_deltas(rarefied)
    rarefied_response = summarize_tcri_all_cell_rarefied_prepost_response(
        rarefied_deltas
    )

    args.deltas_out.parent.mkdir(parents=True, exist_ok=True)
    deltas.to_csv(args.deltas_out, sep="\t", index=False)

    args.response_out.parent.mkdir(parents=True, exist_ok=True)
    response.to_csv(args.response_out, sep="\t", index=False)

    args.rarefied_summary_out.parent.mkdir(parents=True, exist_ok=True)
    rarefied.to_csv(args.rarefied_summary_out, sep="\t", index=False)

    args.rarefied_deltas_out.parent.mkdir(parents=True, exist_ok=True)
    rarefied_deltas.to_csv(args.rarefied_deltas_out, sep="\t", index=False)

    args.rarefied_response_out.parent.mkdir(parents=True, exist_ok=True)
    rarefied_response.to_csv(args.rarefied_response_out, sep="\t", index=False)

    rarefied_figure = plot_tcri_all_cell_rarefied_prepost(rarefied_deltas)
    save_tcri_all_cell_rarefied_prepost_figure(
        rarefied_figure,
        args.rarefied_figure_out,
    )


if __name__ == "__main__":
    main()
