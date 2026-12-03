"""Rank cancer-vaccine TCR datasets for viral-memory analyses."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.datasets import build_vaccine_tcr_dataset_triage
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--datasets",
        type=Path,
        default=Path("data/references/cancer_vaccine_tcr_datasets.tsv"),
        help="Curated cancer-vaccine TCR dataset candidates.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/cancer_vaccine_tcr_dataset_triage.tsv"),
        help="Output TSV path for the ranked vaccine TCR dataset triage table.",
    )
    args = parser.parse_args()

    triage = build_vaccine_tcr_dataset_triage(read_table(args.datasets))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    triage.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
