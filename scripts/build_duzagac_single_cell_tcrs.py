"""Build paired Duzagac single-cell TCR tables from GEO 10x VDJ CSVs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.duzagac import (
    build_duzagac_paired_tcrs,
    build_duzagac_single_cell_sample_manifest,
    summarize_duzagac_paired_tcrs,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--geo-samples",
        type=Path,
        default=Path("results/tables/ls_geo_samples.tsv"),
        help="Parsed GEO sample inventory from scripts/fetch_geo_metadata.py.",
    )
    parser.add_argument(
        "--geo-supplementary-files",
        type=Path,
        default=Path("results/tables/ls_geo_supplementary_files.tsv"),
        help="Parsed GEO supplementary-file inventory.",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/geo/supplementary"),
        help="Directory containing downloaded 10x VDJ CSVs.",
    )
    parser.add_argument(
        "--paired-out",
        type=Path,
        default=Path("data/processed/duzagac_single_cell_paired_tcrs.tsv"),
        help="Output TSV path for paired single-cell alpha-beta TCRs.",
    )
    parser.add_argument(
        "--sample-summary-out",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_sample_summary.tsv"),
        help="Output TSV path for paired-TCR yield per Duzagac sample.",
    )
    args = parser.parse_args()

    sample_manifest = build_duzagac_single_cell_sample_manifest(
        read_table(args.geo_samples),
        read_table(args.geo_supplementary_files),
    )
    paired_tcrs = build_duzagac_paired_tcrs(args.raw_dir, sample_manifest)
    sample_summary = summarize_duzagac_paired_tcrs(sample_manifest, paired_tcrs)

    args.paired_out.parent.mkdir(parents=True, exist_ok=True)
    paired_tcrs.to_csv(args.paired_out, sep="\t", index=False)

    args.sample_summary_out.parent.mkdir(parents=True, exist_ok=True)
    sample_summary.to_csv(args.sample_summary_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
