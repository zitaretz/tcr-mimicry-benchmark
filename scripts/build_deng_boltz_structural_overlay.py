"""Plot Deng native and cross-docked Boltz structures after HLA alignment."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from tcrmimicry.io import read_table
from tcrmimicry.structures import (
    plot_native_cross_dock_structural_overlays,
    save_native_cross_dock_structural_overlays,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--geometry",
        type=Path,
        default=Path("results/tables/deng_boltz_cross_dock_geometry.tsv"),
        help="Native plus cross-dock geometry/contact summary.",
    )
    parser.add_argument(
        "--cross-dock-summary",
        type=Path,
        default=Path("results/tables/deng_boltz_cross_dock_contact_summary.tsv"),
        help="Cross-dock contact-preservation summary.",
    )
    parser.add_argument(
        "--native-model-inputs",
        type=Path,
        default=Path("results/tables/ls_viral_structure_model_inputs.tsv"),
        help="Native structure model input TSV with CDR3 sequences.",
    )
    parser.add_argument(
        "--cross-dock-model-inputs",
        type=Path,
        default=Path("results/tables/deng_boltz_cross_dock_batch.tsv"),
        help="Cross-dock model input TSV with swapped TCR/pMHC sequences.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/figures/deng_boltz_cross_dock_structural_overlay.png"),
        help="Output native/cross-dock structural overlay PNG.",
    )
    parser.add_argument(
        "--out-svg",
        type=Path,
        default=Path("results/figures/deng_boltz_cross_dock_structural_overlay.svg"),
        help="Output native/cross-dock structural overlay SVG.",
    )
    args = parser.parse_args()

    model_inputs = pd.concat(
        [
            read_table(args.native_model_inputs),
            read_table(args.cross_dock_model_inputs),
        ],
        ignore_index=True,
    ).drop_duplicates("model_input_id")
    figure = plot_native_cross_dock_structural_overlays(
        read_table(args.geometry),
        read_table(args.cross_dock_summary),
        model_inputs,
    )

    save_native_cross_dock_structural_overlays(figure, args.out)
    save_native_cross_dock_structural_overlays(figure, args.out_svg)


if __name__ == "__main__":
    main()
