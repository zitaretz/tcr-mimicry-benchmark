"""List missing viral alpha chains for Deng exact-beta structure drivers."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import build_deng_beta_driver_alpha_rescue_queue
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--driver-queue",
        type=Path,
        default=Path("results/tables/deng_beta_driver_structure_queue.tsv"),
        help="Deng exact-beta driver structure-priority queue.",
    )
    parser.add_argument(
        "--sequence-requirements",
        type=Path,
        default=Path("results/tables/ls_viral_structure_sequence_requirements.tsv"),
        help="Per-model TCR-pMHC sequence requirements.",
    )
    parser.add_argument(
        "--sequence-fill-template",
        type=Path,
        default=Path("results/tables/ls_viral_structure_sequence_fill_template.tsv"),
        help="Deduplicated structure sequence fill template.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_beta_driver_alpha_rescue_queue.tsv"),
        help="Output TSV path for missing viral alpha sequence targets.",
    )
    args = parser.parse_args()

    queue = build_deng_beta_driver_alpha_rescue_queue(
        beta_driver_structure_queue=read_table(args.driver_queue),
        sequence_requirements=read_table(args.sequence_requirements),
        sequence_fill_template=read_table(args.sequence_fill_template),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    queue.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
