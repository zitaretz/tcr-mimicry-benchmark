"""Build a readable Markdown atlas for completed LS-vs-viral Boltz cases."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import render_boltz_atlas_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--native-cross-dock-geometry",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_native_cross_dock_geometry.tsv"),
        help="Native plus cross-dock geometry/contact TSV.",
    )
    parser.add_argument(
        "--pair-geometry",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_pair_geometry.tsv"),
        help="Native LS-vs-viral pair geometry TSV.",
    )
    parser.add_argument(
        "--contact-overlap",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_contact_overlap.tsv"),
        help="Native LS-vs-viral contact-overlap TSV.",
    )
    parser.add_argument(
        "--cross-dock-summary",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_cross_dock_contact_summary.tsv"),
        help="Cross-dock contact-preservation summary TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/reports/ls_viral_boltz_structure_atlas.md"),
        help="Output Markdown atlas path.",
    )
    args = parser.parse_args()

    markdown = render_boltz_atlas_markdown(
        native_cross_dock_geometry=read_table(args.native_cross_dock_geometry),
        pair_geometry=read_table(args.pair_geometry),
        contact_overlap=read_table(args.contact_overlap),
        cross_dock_summary=read_table(args.cross_dock_summary),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(markdown, encoding="utf-8")


if __name__ == "__main__":
    main()
