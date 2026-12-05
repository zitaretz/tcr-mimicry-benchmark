"""Score public PDAC post-vaccine TCRs for pre-existence and viral beta neighbors."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    plot_pdac_vaccine_viral_trajectory,
    save_pdac_vaccine_viral_trajectory_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_pdac_vaccine_viral_trajectory


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--paired-tcrs",
        type=Path,
        default=Path("data/processed/pdac_vaccine_paired_tcrs.tsv"),
        help="Paired public PDAC alpha-beta TCR table.",
    )
    parser.add_argument(
        "--viral-tcrs",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Normalized viral TCR specificity table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/pdac_vaccine_viral_trajectory.tsv"),
        help="Output TSV path for PDAC pre-existing viral beta trajectory counts.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/pdac_vaccine_viral_trajectory.png"),
        help="Output PNG path for the PDAC trajectory plot.",
    )
    parser.add_argument(
        "--patient-id",
        default="CTMS1",
        help="Patient to show in the trajectory plot.",
    )
    args = parser.parse_args()

    trajectory = build_pdac_vaccine_viral_trajectory(
        paired_tcrs=read_table(args.paired_tcrs),
        viral_tcrs=read_table(args.viral_tcrs),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    trajectory.to_csv(args.out, sep="\t", index=False)

    figure = plot_pdac_vaccine_viral_trajectory(
        trajectory,
        patient_id=args.patient_id,
    )
    save_pdac_vaccine_viral_trajectory_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
