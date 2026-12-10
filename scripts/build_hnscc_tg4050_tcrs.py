"""Build public TG4050 HNSCC paired TCR tables."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.vaccine import (
    build_hnscc_tg4050_paired_tcrs,
    summarize_hnscc_tg4050_antigen_tcrs,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/geo/hnscc_tg4050/supplementary"),
        help="Directory containing downloaded GSE327189 supplementary files.",
    )
    parser.add_argument(
        "--paired-out",
        type=Path,
        default=Path("data/processed/hnscc_tg4050_paired_tcrs.tsv"),
        help="Output TSV path for paired public TG4050 alpha-beta TCRs.",
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path("results/tables/hnscc_tg4050_antigen_tcr_summary.tsv"),
        help="Output TSV path for paired-TCR yield by top tetramer tag.",
    )
    args = parser.parse_args()

    paired_tcrs = build_hnscc_tg4050_paired_tcrs(args.raw_dir)
    summary = summarize_hnscc_tg4050_antigen_tcrs(paired_tcrs)

    args.paired_out.parent.mkdir(parents=True, exist_ok=True)
    paired_tcrs.to_csv(args.paired_out, sep="\t", index=False)

    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.summary_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
