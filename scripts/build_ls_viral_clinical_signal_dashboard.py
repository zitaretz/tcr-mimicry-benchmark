"""Build the LS-vs-viral clinical-signal dashboard figure."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    plot_clinical_signal_dashboard,
    save_clinical_signal_dashboard_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--row-null",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_stratified_null.tsv"),
        help="Row-level broad recurrent viral-neighbor matched-null TSV.",
    )
    parser.add_argument(
        "--beta-group-null",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_beta_group_stratified_null.tsv"),
        help="Beta-group broad recurrent viral-neighbor matched-null TSV.",
    )
    parser.add_argument(
        "--decoy-clone-context",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_clone_clinical_context.tsv"),
        help="Clone-level Boltz decoy clinical-context TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/figures/ls_viral_clinical_signal_dashboard.png"),
        help="Output PNG path.",
    )
    args = parser.parse_args()

    figure = plot_clinical_signal_dashboard(
        row_null=read_table(args.row_null),
        beta_group_null=read_table(args.beta_group_null),
        decoy_clone_context=read_table(args.decoy_clone_context),
    )
    save_clinical_signal_dashboard_figure(figure, args.out)


if __name__ == "__main__":
    main()
