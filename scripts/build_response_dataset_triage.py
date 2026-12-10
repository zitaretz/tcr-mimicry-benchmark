"""Rank response-linked datasets for viral-mimicry analyses."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.datasets import build_response_dataset_triage
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--icb-datasets",
        type=Path,
        default=Path("data/references/icb_tcri_datasets.tsv"),
        help="Curated ICB TCRi dataset candidates.",
    )
    parser.add_argument(
        "--vaccine-datasets",
        type=Path,
        default=Path("data/references/cancer_vaccine_tcr_datasets.tsv"),
        help="Curated cancer-vaccine TCR dataset candidates.",
    )
    parser.add_argument(
        "--followup-datasets",
        type=Path,
        default=Path("data/references/ls_followup_datasets.tsv"),
        help="Curated LS follow-up and tumour-background dataset candidates.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/response_dataset_triage.tsv"),
        help="Output TSV path for the unified response-dataset triage table.",
    )
    args = parser.parse_args()

    triage = build_response_dataset_triage(
        icb_datasets=read_table(args.icb_datasets),
        vaccine_datasets=read_table(args.vaccine_datasets),
        followup_datasets=read_table(args.followup_datasets),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    triage.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
