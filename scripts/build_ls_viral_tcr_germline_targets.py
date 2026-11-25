"""Deduplicate missing LS-vs-viral TCR variable domains into V/J genes."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import build_tcr_germline_targets


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sequence-targets",
        type=Path,
        default=Path("results/tables/ls_viral_structure_sequence_fill_template.tsv"),
        help="LS-vs-viral structure sequence curation template TSV.",
    )
    parser.add_argument(
        "--sequence-requirements",
        type=Path,
        default=Path("results/tables/ls_viral_structure_sequence_requirements.tsv"),
        help="Per-model LS-vs-viral sequence requirement TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_tcr_germline_targets.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    targets = build_tcr_germline_targets(
        read_table(args.sequence_targets),
        read_table(args.sequence_requirements),
    )
    targets.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
