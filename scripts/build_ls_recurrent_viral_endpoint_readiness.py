"""Summarize clinical endpoint readiness for the broad recurrent LS scan."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import build_recurrent_viral_endpoint_readiness
from tcrmimicry.io import read_table
from tcrmimicry.report import render_recurrent_viral_endpoint_readiness_markdown


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sample-burden",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_sample_burden.tsv"),
        help="Discovery-sample recurrent viral-neighbor burden TSV.",
    )
    parser.add_argument(
        "--feature-support",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_feature_support.tsv"),
        help="Clinical-feature support TSV from the sample sensitivity step.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_endpoint_readiness.tsv"),
        help="Output TSV path for endpoint-readiness rows.",
    )
    parser.add_argument(
        "--report-out",
        type=Path,
        default=Path("results/reports/ls_recurrent_viral_endpoint_readiness.md"),
        help="Output Markdown report path.",
    )
    args = parser.parse_args()

    readiness = build_recurrent_viral_endpoint_readiness(
        sample_burden=read_table(args.sample_burden),
        feature_support=read_table(args.feature_support),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    readiness.to_csv(args.out, sep="\t", index=False)

    args.report_out.parent.mkdir(parents=True, exist_ok=True)
    args.report_out.write_text(
        render_recurrent_viral_endpoint_readiness_markdown(readiness)
    )


if __name__ == "__main__":
    main()
