"""Score Duzagac paired single-cell TCRs against viral-like LS beta groups."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.duzagac import (
    build_duzagac_beta_group_matches,
    summarize_duzagac_beta_group_matches_by_sample,
    summarize_duzagac_beta_group_matches_by_status,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--paired-tcrs",
        type=Path,
        default=Path("data/processed/duzagac_single_cell_paired_tcrs.tsv"),
        help="Paired Duzagac single-cell TCR table.",
    )
    parser.add_argument(
        "--sample-summary",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_sample_summary.tsv"),
        help="Duzagac per-sample paired-TCR yield table.",
    )
    parser.add_argument(
        "--beta-groups",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_beta_group_summary.tsv"),
        help="Recurrent LS viral-neighbor beta-group table.",
    )
    parser.add_argument(
        "--matches-out",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_beta_group_matches.tsv"),
        help="Output TSV path for single-cell exact beta-group matches.",
    )
    parser.add_argument(
        "--sample-score-out",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_beta_group_sample_score.tsv"),
        help="Output TSV path for sample-level match summaries.",
    )
    parser.add_argument(
        "--status-score-out",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_beta_group_status_score.tsv"),
        help="Output TSV path for status-level match summaries.",
    )
    args = parser.parse_args()

    matches = build_duzagac_beta_group_matches(
        paired_tcrs=read_table(args.paired_tcrs, dtype=str, low_memory=False),
        beta_groups=read_table(args.beta_groups, dtype=str, low_memory=False),
    )
    sample_score = summarize_duzagac_beta_group_matches_by_sample(
        sample_summary=read_table(args.sample_summary, dtype=str, low_memory=False),
        matches=matches,
    )
    status_score = summarize_duzagac_beta_group_matches_by_status(sample_score)

    args.matches_out.parent.mkdir(parents=True, exist_ok=True)
    matches.to_csv(args.matches_out, sep="\t", index=False)

    args.sample_score_out.parent.mkdir(parents=True, exist_ok=True)
    sample_score.to_csv(args.sample_score_out, sep="\t", index=False)

    args.status_score_out.parent.mkdir(parents=True, exist_ok=True)
    status_score.to_csv(args.status_score_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
