"""List LS-vs-viral Boltz CDR3-to-peptide contacts."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.structures import (
    build_structure_contact_overlap,
    build_structure_contacts,
    plot_structure_contact_footprint,
    save_structure_contact_footprint,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--boltz-run-summary",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_run_summary.tsv"),
        help="Boltz run summary TSV.",
    )
    parser.add_argument(
        "--model-inputs",
        type=Path,
        default=Path("results/tables/ls_viral_structure_model_inputs.tsv"),
        help="Full LS-vs-viral structure model input TSV with CDR3 sequences.",
    )
    parser.add_argument(
        "--out-contacts",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_cdr3_peptide_contacts.tsv"),
        help="Output atom-level CDR3-to-peptide contact TSV.",
    )
    parser.add_argument(
        "--out-overlap",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_contact_overlap.tsv"),
        help="Output LS-vs-viral contact-overlap TSV.",
    )
    parser.add_argument(
        "--out-figure",
        type=Path,
        default=Path("results/figures/ls_viral_boltz_first_contact_footprint.png"),
        help="Output CDR3-to-peptide footprint PNG for the first completed pair.",
    )
    parser.add_argument(
        "--cutoff-angstrom",
        type=float,
        default=4.0,
        help="Maximum heavy-atom distance for a contact.",
    )
    args = parser.parse_args()

    contacts = build_structure_contacts(
        read_table(args.boltz_run_summary),
        read_table(args.model_inputs),
        cutoff_angstrom=args.cutoff_angstrom,
    )
    overlap = build_structure_contact_overlap(contacts)

    args.out_contacts.parent.mkdir(parents=True, exist_ok=True)
    contacts.to_csv(args.out_contacts, sep="\t", index=False)

    args.out_overlap.parent.mkdir(parents=True, exist_ok=True)
    overlap.to_csv(args.out_overlap, sep="\t", index=False)

    if overlap.empty:
        return

    figure = plot_structure_contact_footprint(overlap.iloc[0], contacts)
    save_structure_contact_footprint(figure, args.out_figure)


if __name__ == "__main__":
    main()
