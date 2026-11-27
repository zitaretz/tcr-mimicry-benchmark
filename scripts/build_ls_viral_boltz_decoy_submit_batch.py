"""Build the first Boltz submission manifest for matched wrong-pMHC decoys."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import build_boltz_decoy_submit_batch


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--decoy-batch",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_batch.tsv"),
        help="Matched wrong-pMHC Boltz decoy manifest TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_submit_batch.tsv"),
        help="Output prioritized Boltz decoy submission TSV.",
    )
    parser.add_argument(
        "--max-rows",
        type=int,
        default=25,
        help="Maximum number of decoy jobs to include in the first null run.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    batch = build_boltz_decoy_submit_batch(
        read_table(args.decoy_batch),
        max_rows=args.max_rows,
    )
    batch.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
