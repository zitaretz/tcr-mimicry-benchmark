"""Build the Deng Boltz submission manifest for wrong-pMHC decoys."""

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
        default=Path("results/tables/deng_boltz_decoy_batch.tsv"),
        help="Deng wrong-pMHC Boltz decoy manifest TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_boltz_decoy_submit_batch.tsv"),
        help="Output prioritized Deng Boltz decoy submission TSV.",
    )
    parser.add_argument(
        "--max-rows",
        type=int,
        default=12,
        help="Maximum number of Deng decoy jobs to include.",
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
