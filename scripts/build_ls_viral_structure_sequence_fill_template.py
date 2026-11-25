"""Build a fillable LS-vs-viral structure sequence curation sheet."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from tcrmimicry.io import read_table
from tcrmimicry.modeling import build_structure_sequence_fill_template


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
        default=Path("results/tables/ls_viral_structure_sequence_fill_template.tsv"),
        help="Output TSV path.",
    )
    parser.add_argument(
        "--sequence-sources",
        type=Path,
        default=Path("data/references/structure_sequences.tsv"),
        help="Curated structure sequence source TSV.",
    )
    parser.add_argument(
        "--tcr-variable-sources",
        type=Path,
        default=Path("results/tables/ls_viral_tcr_variable_sequences.tsv"),
        help="Assembled TCR variable-domain sequence source TSV.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    template = build_structure_sequence_fill_template(
        read_table(args.sequence_targets),
        pd.concat(
            [
                read_table(args.sequence_sources),
                read_table(args.tcr_variable_sources),
            ],
            ignore_index=True,
        ),
    )
    template.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
