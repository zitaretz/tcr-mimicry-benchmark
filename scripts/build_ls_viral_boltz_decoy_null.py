"""Compare observed cross-dock Boltz scores with wrong-pMHC decoys."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.structures import build_boltz_decoy_null


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--cross-dock-contact-summary",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_cross_dock_contact_summary.tsv"),
        help="Observed LS-vs-viral cross-dock contact-preservation TSV.",
    )
    parser.add_argument(
        "--decoy-run-summary",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_run_summary.tsv"),
        help="Matched wrong-pMHC Boltz decoy run summary TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_null.tsv"),
        help="Output observed-vs-decoy score null TSV.",
    )
    args = parser.parse_args()

    null = build_boltz_decoy_null(
        cross_dock_contact_summary=read_table(args.cross_dock_contact_summary),
        decoy_run_summary=read_table(args.decoy_run_summary),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    null.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
