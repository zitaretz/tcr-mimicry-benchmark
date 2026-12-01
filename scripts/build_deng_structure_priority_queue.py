"""Rank Deng-supported LS-vs-viral candidates for future structure runs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import build_deng_structure_priority_queue
from tcrmimicry.figures import (
    plot_deng_structure_priority_queue,
    save_deng_structure_priority_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--hla-beta-groups",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_hla_beta_group_summary.tsv"),
        help="HLA-compatible Deng/Vilar beta-group summary.",
    )
    parser.add_argument(
        "--candidates",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_shortlist.tsv"),
        help="LS-vs-viral candidate shortlist.",
    )
    parser.add_argument(
        "--boltz-runs",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_run_summary.tsv"),
        help="Completed native Boltz run summary.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_structure_priority_queue.tsv"),
        help="Output TSV path for Deng-supported structure priorities.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_structure_priority_queue.png"),
        help="Output PNG path for the structure-priority queue.",
    )
    args = parser.parse_args()

    queue = build_deng_structure_priority_queue(
        hla_beta_group_summary=read_table(args.hla_beta_groups),
        candidate_shortlist=read_table(args.candidates),
        boltz_run_summary=read_table(args.boltz_runs),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    queue.to_csv(args.out, sep="\t", index=False)

    figure = plot_deng_structure_priority_queue(queue)
    save_deng_structure_priority_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
