"""Join Boltz structure metrics onto LS-vs-viral clinical context."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import build_structure_clinical_context
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--candidate-clinical-overlap",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_clinical_overlap.tsv"),
        help="Candidate-level LS-vs-viral clinical overlap TSV.",
    )
    parser.add_argument(
        "--pair-geometry",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_pair_geometry.tsv"),
        help="Native LS-vs-viral Boltz geometry TSV.",
    )
    parser.add_argument(
        "--contact-overlap",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_contact_overlap.tsv"),
        help="Native CDR3-to-peptide contact-overlap TSV.",
    )
    parser.add_argument(
        "--cross-dock-contact-summary",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_cross_dock_contact_summary.tsv"),
        help="Cross-dock CDR3-beta contact-preservation TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_structure_clinical_context.tsv"),
        help="Output candidate-level structure plus clinical TSV.",
    )
    args = parser.parse_args()

    context = build_structure_clinical_context(
        candidate_clinical_overlap=read_table(args.candidate_clinical_overlap),
        pair_geometry=read_table(args.pair_geometry),
        contact_overlap=read_table(args.contact_overlap),
        cross_dock_contact_summary=read_table(args.cross_dock_contact_summary),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    context.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
