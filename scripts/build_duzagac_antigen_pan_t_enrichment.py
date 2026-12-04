"""Compare Duzagac antigen-specific wells to patient-matched pan-T wells."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.duzagac import (
    build_duzagac_antigen_pan_t_enrichment,
    summarize_duzagac_antigen_pan_t_by_status,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--matches",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_beta_group_matches.tsv"),
        help="Per-cell Duzagac beta-group match table.",
    )
    parser.add_argument(
        "--sample-score",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_beta_group_sample_score.tsv"),
        help="Duzagac sample-level beta-group score table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/duzagac_antigen_pan_t_enrichment.tsv"),
        help="Output TSV path for antigen-specific versus pan-T enrichment.",
    )
    parser.add_argument(
        "--status-out",
        type=Path,
        default=Path("results/tables/duzagac_antigen_pan_t_status_summary.tsv"),
        help="Output TSV path for LS-status antigen-specific versus pan-T summary.",
    )
    args = parser.parse_args()

    enrichment = build_duzagac_antigen_pan_t_enrichment(
        sample_scores=read_table(args.sample_score, dtype=str, low_memory=False),
        matches=read_table(args.matches, dtype=str, low_memory=False),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    enrichment.to_csv(args.out, sep="\t", index=False)

    status_summary = summarize_duzagac_antigen_pan_t_by_status(enrichment)
    args.status_out.parent.mkdir(parents=True, exist_ok=True)
    status_summary.to_csv(args.status_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
