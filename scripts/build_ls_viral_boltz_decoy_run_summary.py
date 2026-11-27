"""Summarize downloaded matched wrong-pMHC Boltz decoy jobs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import build_boltz_decoy_run_summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--batch",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_submit_batch.tsv"),
        help="Boltz decoy submission manifest TSV.",
    )
    parser.add_argument(
        "--experiments-dir",
        type=Path,
        default=Path("results/boltz_experiments"),
        help="Directory containing one downloaded Boltz run folder per run name.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_run_summary.tsv"),
        help="Output Boltz decoy run summary TSV.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    summary = build_boltz_decoy_run_summary(
        read_table(args.batch),
        args.experiments_dir,
    )
    summary.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
