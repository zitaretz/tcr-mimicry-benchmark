"""Match public SOTON dMMR CRC TCR-beta rows to recurrent LS beta groups."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.soton import build_soton_ls_viral_overlap, build_soton_ls_viral_summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--tcrb",
        type=Path,
        default=Path("data/processed/soton_dmmr_crc_tcr_beta.tsv"),
        help="Normalized productive SOTON dMMR CRC TCR-beta rows.",
    )
    parser.add_argument(
        "--beta-groups",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_beta_group_summary.tsv"),
        help="Epitope-specific recurrent LS beta groups.",
    )
    parser.add_argument(
        "--out-overlap",
        type=Path,
        default=Path("results/tables/soton_dmmr_crc_ls_viral_overlap.tsv"),
        help="Output exact sample-level SOTON dMMR CRC overlap TSV.",
    )
    parser.add_argument(
        "--out-summary",
        type=Path,
        default=Path("results/tables/soton_dmmr_crc_ls_viral_overlap_summary.tsv"),
        help="Output beta-group SOTON dMMR CRC overlap summary TSV.",
    )
    args = parser.parse_args()

    overlap = build_soton_ls_viral_overlap(
        tcrb=read_table(args.tcrb),
        beta_groups=read_table(args.beta_groups),
    )
    summary = build_soton_ls_viral_summary(
        beta_groups=read_table(args.beta_groups),
        overlap=overlap,
    )

    args.out_overlap.parent.mkdir(parents=True, exist_ok=True)
    args.out_summary.parent.mkdir(parents=True, exist_ok=True)
    overlap.to_csv(args.out_overlap, sep="\t", index=False)
    summary.to_csv(args.out_summary, sep="\t", index=False)


if __name__ == "__main__":
    main()
