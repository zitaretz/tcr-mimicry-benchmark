"""Summarize public PDAC vaccine scTCR access from GSE222011."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_pdac_geo_patient_access, build_pdac_geo_sample_access


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--samples",
        type=Path,
        default=Path("results/tables/pdac_vaccine_geo_samples.tsv"),
        help="Parsed GSE222011 sample table from fetch_geo_metadata.py.",
    )
    parser.add_argument(
        "--supplementary-files",
        type=Path,
        default=Path("results/tables/pdac_vaccine_geo_supplementary_files.tsv"),
        help="Parsed GSE222011 supplementary-file table from fetch_geo_metadata.py.",
    )
    parser.add_argument(
        "--out-samples",
        type=Path,
        default=Path("results/tables/pdac_vaccine_geo_sample_access.tsv"),
        help="Output TSV path for parsed PDAC sample-level access.",
    )
    parser.add_argument(
        "--out-patients",
        type=Path,
        default=Path("results/tables/pdac_vaccine_geo_patient_access.tsv"),
        help="Output TSV path for parsed PDAC patient-level access.",
    )
    args = parser.parse_args()

    sample_access = build_pdac_geo_sample_access(
        read_table(args.samples),
        read_table(args.supplementary_files),
    )
    patient_access = build_pdac_geo_patient_access(sample_access)

    args.out_samples.parent.mkdir(parents=True, exist_ok=True)
    sample_access.to_csv(args.out_samples, sep="\t", index=False)
    patient_access.to_csv(args.out_patients, sep="\t", index=False)


if __name__ == "__main__":
    main()
