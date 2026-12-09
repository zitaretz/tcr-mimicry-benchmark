"""Build denominator tables for SOTON dMMR CRC exact LS beta-chain hits."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.soton import (
    build_soton_sample_context,
    build_soton_sample_type_context,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--tcrb",
        type=Path,
        default=Path("data/processed/soton_dmmr_crc_tcr_beta.tsv"),
        help="Normalized productive SOTON dMMR CRC TCR-beta rows.",
    )
    parser.add_argument(
        "--overlap",
        type=Path,
        default=Path("results/tables/soton_dmmr_crc_ls_viral_overlap.tsv"),
        help="Sample-level SOTON exact recurrent LS beta-chain overlap TSV.",
    )
    parser.add_argument(
        "--out-samples",
        type=Path,
        default=Path("results/tables/soton_dmmr_crc_sample_context.tsv"),
        help="Output SOTON sample denominator TSV.",
    )
    parser.add_argument(
        "--out-sample-types",
        type=Path,
        default=Path("results/tables/soton_dmmr_crc_sample_type_context.tsv"),
        help="Output SOTON tumor/normal denominator TSV.",
    )
    args = parser.parse_args()

    sample_context = build_soton_sample_context(
        tcrb=read_table(args.tcrb),
        overlap=read_table(args.overlap),
    )
    sample_type_context = build_soton_sample_type_context(sample_context)

    args.out_samples.parent.mkdir(parents=True, exist_ok=True)
    args.out_sample_types.parent.mkdir(parents=True, exist_ok=True)
    sample_context.to_csv(args.out_samples, sep="\t", index=False)
    sample_type_context.to_csv(args.out_sample_types, sep="\t", index=False)


if __name__ == "__main__":
    main()
