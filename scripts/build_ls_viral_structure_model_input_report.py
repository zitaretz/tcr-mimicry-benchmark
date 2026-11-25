"""Build inspection tables for LS-vs-viral TCR-pMHC model inputs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.report import build_model_input_report

OUTPUTS = {
    "summary": "ls_viral_structure_model_input_summary.tsv",
    "ready": "ls_viral_ready_model_inputs.tsv",
    "blocked": "ls_viral_blocked_model_inputs.tsv",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model-inputs",
        type=Path,
        default=Path("results/tables/ls_viral_structure_model_inputs.tsv"),
        help="LS-vs-viral structure model input manifest TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/tables"),
        help="Directory for model input report TSVs.",
    )
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    report = build_model_input_report(read_table(args.model_inputs))

    for name, filename in OUTPUTS.items():
        report[name].to_csv(args.out_dir / filename, sep="\t", index=False)


if __name__ == "__main__":
    main()
