"""Match GSE164522 CRC single-cell VDJ rows to recurrent LS beta groups."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.crc_scvdj import (
    build_crc_sctcr_ls_viral_overlap,
    build_crc_sctcr_ls_viral_summary,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--cells",
        type=Path,
        default=Path("data/processed/crc_gse164522_paired_tcrs.tsv"),
        help="Normalized GSE164522 paired alpha-beta TCR table.",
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
        default=Path("results/tables/crc_gse164522_ls_viral_overlap.tsv"),
        help="Output exact GSE164522 single-cell LS-viral overlap TSV.",
    )
    parser.add_argument(
        "--out-summary",
        type=Path,
        default=Path("results/tables/crc_gse164522_ls_viral_overlap_summary.tsv"),
        help="Output beta-group GSE164522 overlap summary TSV.",
    )
    args = parser.parse_args()

    overlap = build_crc_sctcr_ls_viral_overlap(
        cells=read_table(args.cells),
        beta_groups=read_table(args.beta_groups),
    )
    summary = build_crc_sctcr_ls_viral_summary(
        beta_groups=read_table(args.beta_groups),
        overlap=overlap,
    )

    args.out_overlap.parent.mkdir(parents=True, exist_ok=True)
    args.out_summary.parent.mkdir(parents=True, exist_ok=True)
    overlap.to_csv(args.out_overlap, sep="\t", index=False)
    summary.to_csv(args.out_summary, sep="\t", index=False)


if __name__ == "__main__":
    main()
