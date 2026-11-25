"""Build untrained baseline scores for the LS-vs-viral benchmark."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.baselines import build_baseline_scores, summarize_baseline_scores
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--features",
        type=Path,
        default=Path("data/processed/ls_viral_benchmark_features.tsv"),
        help="Numeric feature table for the labeled LS-vs-viral benchmark.",
    )
    parser.add_argument(
        "--scores-out",
        type=Path,
        default=Path("data/processed/ls_viral_baseline_scores.tsv"),
        help="Output TSV path for per-example baseline scores.",
    )
    parser.add_argument(
        "--metrics-out",
        type=Path,
        default=Path("results/tables/ls_viral_baseline_metrics.tsv"),
        help="Output TSV path for score-level baseline metrics.",
    )
    args = parser.parse_args()

    args.scores_out.parent.mkdir(parents=True, exist_ok=True)
    args.metrics_out.parent.mkdir(parents=True, exist_ok=True)

    scores = build_baseline_scores(read_table(args.features))
    metrics = summarize_baseline_scores(scores)

    scores.to_csv(args.scores_out, sep="\t", index=False)
    metrics.to_csv(args.metrics_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
