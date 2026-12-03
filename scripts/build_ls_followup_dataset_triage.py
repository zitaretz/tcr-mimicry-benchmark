"""Rank follow-up public datasets for LS viral-mimicry analyses."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.datasets import build_followup_dataset_triage
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--datasets",
        type=Path,
        default=Path("data/references/ls_followup_datasets.tsv"),
        help="Curated follow-up public dataset candidates.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_followup_dataset_triage.tsv"),
        help="Output TSV path for the ranked dataset triage table.",
    )
    args = parser.parse_args()

    triage = build_followup_dataset_triage(read_table(args.datasets))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    triage.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
