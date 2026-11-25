"""Assemble LS-vs-viral TCR variable-domain sequence sources."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import build_tcr_variable_sequence_sources


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sequence-targets",
        type=Path,
        default=Path("results/tables/ls_viral_structure_sequence_targets.tsv"),
        help="Deduplicated LS-vs-viral structure sequence target TSV.",
    )
    parser.add_argument(
        "--germline-sources",
        type=Path,
        default=Path("data/references/tcr_germline_sequences.tsv"),
        help="Curated TCR germline sequence source TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_tcr_variable_sequences.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    sources = build_tcr_variable_sequence_sources(
        read_table(args.sequence_targets),
        read_table(args.germline_sources),
    )
    sources.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
