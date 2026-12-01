"""Summarize HLA-compatible Deng/Vilar beta hits by recurrent beta group."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import build_deng_beta_atlas_hla_beta_group_summary
from tcrmimicry.figures import (
    plot_deng_beta_atlas_hla_beta_group_summary,
    save_deng_beta_atlas_hla_beta_group_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--matches",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_hla_matches.tsv"),
        help="Exact LS beta matches with donor HLA flags.",
    )
    parser.add_argument(
        "--beta-groups",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_beta_group_summary.tsv"),
        help="Recurrent LS beta-group summary with viral-neighbor annotations.",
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
        default=Path("results/tables/deng_beta_atlas_hla_beta_group_summary.tsv"),
        help="Output TSV path for HLA-compatible beta-group summaries.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_beta_atlas_hla_beta_group_summary.png"),
        help="Output PNG path for the HLA-compatible beta-group summary.",
    )
    args = parser.parse_args()

    summary = build_deng_beta_atlas_hla_beta_group_summary(
        matches=read_table(args.matches),
        beta_groups=read_table(args.beta_groups),
        candidate_shortlist=read_table(args.candidates),
        boltz_run_summary=read_table(args.boltz_runs),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.out, sep="\t", index=False)

    figure = plot_deng_beta_atlas_hla_beta_group_summary(summary)
    save_deng_beta_atlas_hla_beta_group_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
