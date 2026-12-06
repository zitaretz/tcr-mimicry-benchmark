"""Normalize the public GSE164522 colorectal cancer paired VDJ table."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.crc_scvdj import (
    build_crc_sctcr_sample_summary,
    normalize_gse164522_vdj,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--vdj",
        type=Path,
        default=Path("data/raw/geo/crc_gse164522/GSE164522_vdj_final.csv.gz"),
        help="Downloaded public GSE164522 final VDJ CSV.",
    )
    parser.add_argument(
        "--out-cells",
        type=Path,
        default=Path("data/processed/crc_gse164522_paired_tcrs.tsv"),
        help="Output normalized paired GSE164522 alpha-beta TCR table.",
    )
    parser.add_argument(
        "--out-samples",
        type=Path,
        default=Path("results/tables/crc_gse164522_sample_summary.tsv"),
        help="Output GSE164522 sample-level paired-cell summary.",
    )
    args = parser.parse_args()

    cells = normalize_gse164522_vdj(read_table(args.vdj, low_memory=False))
    samples = build_crc_sctcr_sample_summary(cells)

    args.out_cells.parent.mkdir(parents=True, exist_ok=True)
    args.out_samples.parent.mkdir(parents=True, exist_ok=True)
    cells.to_csv(args.out_cells, sep="\t", index=False)
    samples.to_csv(args.out_samples, sep="\t", index=False)


if __name__ == "__main__":
    main()
