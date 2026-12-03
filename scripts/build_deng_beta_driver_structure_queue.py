"""Rank Deng exact-beta drivers that have LS-vs-viral structure candidates."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import build_deng_beta_driver_structure_queue
from tcrmimicry.figures import (
    plot_deng_beta_driver_structure_queue,
    save_deng_beta_driver_structure_queue_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--structure-queue",
        type=Path,
        default=Path("results/tables/deng_structure_priority_queue.tsv"),
        help="Deng-supported structure-priority queue.",
    )
    parser.add_argument(
        "--beta-drivers",
        type=Path,
        default=Path("results/tables/deng_specificity_beta_group_drivers.tsv"),
        help="Exact beta-group status drivers.",
    )
    parser.add_argument(
        "--boltz-runs",
        type=Path,
        default=Path("results/tables/deng_boltz_append_run_summary.tsv"),
        help="Completed Deng-priority native Boltz run summary.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_beta_driver_structure_queue.tsv"),
        help="Output TSV path for exact-beta driver structure priorities.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_beta_driver_structure_queue.png"),
        help="Output PNG path for exact-beta driver structure priorities.",
    )
    args = parser.parse_args()

    queue = build_deng_beta_driver_structure_queue(
        structure_priority_queue=read_table(args.structure_queue),
        beta_group_drivers=read_table(args.beta_drivers),
        boltz_run_summary=read_table(args.boltz_runs),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    queue.to_csv(args.out, sep="\t", index=False)

    figure = plot_deng_beta_driver_structure_queue(queue)
    save_deng_beta_driver_structure_queue_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
