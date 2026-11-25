"""Summarize unique LS-vs-viral structure sequence targets."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import build_structure_sequence_target_summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sequence-targets",
        type=Path,
        default=Path("results/tables/ls_viral_structure_sequence_targets.tsv"),
        help="Deduplicated LS-vs-viral structure sequence target TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_structure_sequence_target_summary.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    summary = build_structure_sequence_target_summary(read_table(args.sequence_targets))
    summary.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
