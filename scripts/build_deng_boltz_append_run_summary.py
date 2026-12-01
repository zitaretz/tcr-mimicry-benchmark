"""Summarize downloaded Deng-prioritized Boltz append jobs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import build_deng_priority_boltz_run_summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--batch",
        type=Path,
        default=Path("results/tables/deng_boltz_append_batch.tsv"),
        help="Deng-prioritized Boltz append manifest TSV.",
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
        default=Path("results/tables/deng_boltz_append_run_summary.tsv"),
        help="Output Deng-prioritized Boltz run summary TSV.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    summary = build_deng_priority_boltz_run_summary(
        read_table(args.batch),
        args.experiments_dir,
    )
    summary.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
