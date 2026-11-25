"""Build compact v0.1 report tables for the LS-vs-viral benchmark."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import build_benchmark_report

OUTPUTS = {
    "overview": "ls_viral_report_overview.tsv",
    "positive_clones": "ls_viral_report_positive_clones.tsv",
    "positive_viral_species": "ls_viral_report_positive_viral_species.tsv",
    "baseline_leaderboard": "ls_viral_report_baseline_leaderboard.tsv",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--clone-summary",
        type=Path,
        default=Path("results/tables/ls_viral_benchmark_clone_summary.tsv"),
        help="Per-clone benchmark summary TSV.",
    )
    parser.add_argument(
        "--viral-species-summary",
        type=Path,
        default=Path("results/tables/ls_viral_benchmark_viral_species_summary.tsv"),
        help="Per-viral-species benchmark summary TSV.",
    )
    parser.add_argument(
        "--peptide-quantiles",
        type=Path,
        default=Path("results/tables/ls_viral_benchmark_peptide_quantiles.tsv"),
        help="Peptide quantile summary TSV.",
    )
    parser.add_argument(
        "--baseline-metrics",
        type=Path,
        default=Path("results/tables/ls_viral_baseline_metrics.tsv"),
        help="Baseline metric summary TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/tables"),
        help="Directory for report TSVs.",
    )
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    report = build_benchmark_report(
        clone_summary=read_table(args.clone_summary),
        viral_species_summary=read_table(args.viral_species_summary),
        peptide_quantiles=read_table(args.peptide_quantiles),
        baseline_metrics=read_table(args.baseline_metrics),
    )

    for name, filename in OUTPUTS.items():
        report[name].to_csv(args.out_dir / filename, sep="\t", index=False)


if __name__ == "__main__":
    main()
