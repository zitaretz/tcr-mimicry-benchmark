"""Compare native and cross-docked LS-vs-viral Boltz contacts."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from tcrmimicry.io import read_table
from tcrmimicry.structures import (
    build_native_cross_dock_contact_summary,
    build_native_cross_dock_geometry,
    build_structure_contacts,
    plot_native_cross_dock_contact_grid,
    save_native_cross_dock_contact_grid,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--native-run-summary",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_run_summary.tsv"),
        help="Native Boltz run summary TSV.",
    )
    parser.add_argument(
        "--cross-dock-run-summary",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_cross_dock_run_summary.tsv"),
        help="Cross-dock Boltz run summary TSV.",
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
        default=Path("results/tables/ls_viral_boltz_cross_dock_batch.tsv"),
        help="Cross-dock model input TSV with swapped TCR/pMHC sequences.",
    )
    parser.add_argument(
        "--out-contacts",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_native_cross_dock_contacts.tsv"),
        help="Output raw native plus cross-dock CDR3-to-peptide contacts.",
    )
    parser.add_argument(
        "--out-geometry",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_native_cross_dock_geometry.tsv"),
        help="Output native plus cross-dock geometry/contact summary.",
    )
    parser.add_argument(
        "--out-summary",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_cross_dock_contact_summary.tsv"),
        help="Output cross-dock contact-preservation summary.",
    )
    parser.add_argument(
        "--out-figure",
        type=Path,
        default=Path(
            "results/figures/ls_viral_boltz_native_cross_dock_contacts.png"
        ),
        help="Output 2x2 native/cross-dock contact PNG.",
    )
    parser.add_argument(
        "--cutoff-angstrom",
        type=float,
        default=4.0,
        help="Maximum heavy-atom distance for a contact.",
    )
    args = parser.parse_args()

    native_run_summary = read_table(args.native_run_summary)
    cross_dock_run_summary = read_table(args.cross_dock_run_summary)
    native_model_inputs = read_table(args.native_model_inputs)
    cross_dock_model_inputs = read_table(args.cross_dock_model_inputs)
    contacts = pd.concat(
        [
            build_structure_contacts(
                native_run_summary,
                native_model_inputs,
                cutoff_angstrom=args.cutoff_angstrom,
            ),
            build_structure_contacts(
                cross_dock_run_summary,
                cross_dock_model_inputs,
                cutoff_angstrom=args.cutoff_angstrom,
            ),
        ],
        ignore_index=True,
    )
    geometry = build_native_cross_dock_geometry(
        native_run_summary,
        cross_dock_run_summary,
        native_model_inputs,
        cross_dock_model_inputs,
        contacts,
    )
    summary = build_native_cross_dock_contact_summary(geometry)

    args.out_contacts.parent.mkdir(parents=True, exist_ok=True)
    contacts.to_csv(args.out_contacts, sep="\t", index=False)

    args.out_geometry.parent.mkdir(parents=True, exist_ok=True)
    geometry.to_csv(args.out_geometry, sep="\t", index=False)

    args.out_summary.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.out_summary, sep="\t", index=False)

    if geometry.empty:
        return

    figure = plot_native_cross_dock_contact_grid(geometry, contacts)
    save_native_cross_dock_contact_grid(figure, args.out_figure)


if __name__ == "__main__":
    main()
