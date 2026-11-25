"""Select the first paired LS-vs-viral structure models to run."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import build_top_ready_model_report

OUTPUTS = {
    "ready_pairs": "ls_viral_ready_model_pairs.tsv",
    "top_ready_model_inputs": "ls_viral_top_ready_model_inputs.tsv",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--ready-model-inputs",
        type=Path,
        default=Path("results/tables/ls_viral_ready_model_inputs.tsv"),
        help="Ready LS-vs-viral structure model input TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/tables"),
        help="Directory for top ready model TSVs.",
    )
    parser.add_argument(
        "--max-pairs",
        type=int,
        default=2,
        help="Number of mirrored LS/viral candidate pairs to select.",
    )
    parser.add_argument(
        "--batch-name",
        default="first_boltz_af3_smoke",
        help="Batch label for selected model input rows.",
    )
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    report = build_top_ready_model_report(
        read_table(args.ready_model_inputs),
        max_pairs=args.max_pairs,
        batch_name=args.batch_name,
    )

    for name, filename in OUTPUTS.items():
        report[name].to_csv(args.out_dir / filename, sep="\t", index=False)


if __name__ == "__main__":
    main()
