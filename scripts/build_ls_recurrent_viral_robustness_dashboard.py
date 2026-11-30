"""Build the recurrent LS viral-neighbor robustness dashboard."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    plot_recurrent_viral_robustness_dashboard,
    save_recurrent_viral_robustness_dashboard_figure,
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
        "--species-sensitivity",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_species_sensitivity.tsv"),
        help="Viral-species leave-one-out sensitivity TSV.",
    )
    parser.add_argument(
        "--epitope-sensitivity",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_epitope_sensitivity.tsv"),
        help="LS-epitope leave-one-out sensitivity TSV.",
    )
    parser.add_argument(
        "--sample-sensitivity",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_sample_sensitivity.tsv"),
        help="Discovery-sample leave-one-out sensitivity TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/figures/ls_recurrent_viral_robustness_dashboard.png"),
        help="Output PNG path.",
    )
    args = parser.parse_args()

    figure = plot_recurrent_viral_robustness_dashboard(
        row_null=read_table(args.row_null),
        beta_group_null=read_table(args.beta_group_null),
        species_sensitivity=read_table(args.species_sensitivity),
        epitope_sensitivity=read_table(args.epitope_sensitivity),
        sample_sensitivity=read_table(args.sample_sensitivity),
    )
    save_recurrent_viral_robustness_dashboard_figure(figure, args.out)


if __name__ == "__main__":
    main()
