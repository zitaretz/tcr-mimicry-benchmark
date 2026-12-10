"""Overlay TCRi NSCLC MANA/Viral clonotypes with public viral beta chains."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    plot_tcri_nsclc_public_viral_overlay,
    save_tcri_nsclc_public_viral_overlay_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.tcri import (
    build_tcri_public_viral_diversity,
    build_tcri_public_viral_overlay,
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
        "--viral-tcrs",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Public viral TCR reference table.",
    )
    parser.add_argument(
        "--max-cdr3b-edit-distance",
        type=int,
        default=3,
        help="Largest beta-chain edit distance to call a public viral neighbor.",
    )
    parser.add_argument(
        "--overlay-out",
        type=Path,
        default=Path("results/tables/tcri_nsclc_public_viral_overlay.tsv"),
        help="Output TSV path for the Figure 4 public viral overlay.",
    )
    parser.add_argument(
        "--diversity-out",
        type=Path,
        default=Path("results/tables/tcri_nsclc_public_viral_diversity.tsv"),
        help="Output TSV path for strict exact-HLA public viral diversity.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/tcri_nsclc_public_viral_overlay.png"),
        help="Output PNG path for the public viral overlay figure.",
    )
    args = parser.parse_args()

    overlay = build_tcri_public_viral_overlay(
        cell_context=read_table(args.cell_context),
        viral_tcrs=read_table(args.viral_tcrs),
        max_cdr3b_edit_distance=args.max_cdr3b_edit_distance,
    )
    figure = plot_tcri_nsclc_public_viral_overlay(overlay)
    diversity = build_tcri_public_viral_diversity(overlay)

    args.overlay_out.parent.mkdir(parents=True, exist_ok=True)
    args.diversity_out.parent.mkdir(parents=True, exist_ok=True)
    overlay.to_csv(args.overlay_out, sep="\t", index=False)
    diversity.to_csv(args.diversity_out, sep="\t", index=False)
    save_tcri_nsclc_public_viral_overlay_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
