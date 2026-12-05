"""Build paired public autogene-cevumeran single-cell TCR tables."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import (
    build_pdac_vaccine_paired_tcrs,
    build_pdac_vaccine_tcr_sample_manifest,
    summarize_pdac_vaccine_paired_tcrs,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sample-access",
        type=Path,
        default=Path("results/tables/pdac_vaccine_geo_sample_access.tsv"),
        help="Parsed public GSE222011 sample-access table.",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/geo/pdac_vaccine/supplementary"),
        help="Directory containing downloaded GSE222011 TCR contig CSVs.",
    )
    parser.add_argument(
        "--paired-out",
        type=Path,
        default=Path("data/processed/pdac_vaccine_paired_tcrs.tsv"),
        help="Output TSV path for paired public PDAC alpha-beta TCRs.",
    )
    parser.add_argument(
        "--sample-summary-out",
        type=Path,
        default=Path("results/tables/pdac_vaccine_tcr_sample_summary.tsv"),
        help="Output TSV path for paired-TCR yield by PDAC sample.",
    )
    args = parser.parse_args()

    sample_manifest = build_pdac_vaccine_tcr_sample_manifest(
        read_table(args.sample_access)
    )
    paired_tcrs = build_pdac_vaccine_paired_tcrs(args.raw_dir, sample_manifest)
    sample_summary = summarize_pdac_vaccine_paired_tcrs(
        sample_manifest,
        paired_tcrs,
    )

    args.paired_out.parent.mkdir(parents=True, exist_ok=True)
    paired_tcrs.to_csv(args.paired_out, sep="\t", index=False)

    args.sample_summary_out.parent.mkdir(parents=True, exist_ok=True)
    sample_summary.to_csv(args.sample_summary_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
