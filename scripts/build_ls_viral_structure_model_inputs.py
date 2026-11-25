"""Build ready LS-vs-viral TCR-pMHC model input packages."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import (
    alphafold3_model_input,
    build_structure_model_inputs,
    multichain_fasta_model_input,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model-plan",
        type=Path,
        default=Path("results/tables/ls_viral_structure_model_plan.tsv"),
        help="Planned LS-vs-viral TCR-pMHC model TSV.",
    )
    parser.add_argument(
        "--sequence-requirements",
        type=Path,
        default=Path("results/tables/ls_viral_structure_sequence_requirements.tsv"),
        help="Per-model LS-vs-viral sequence requirement TSV.",
    )
    parser.add_argument(
        "--sequence-fill-template",
        type=Path,
        default=Path("results/tables/ls_viral_structure_sequence_fill_template.tsv"),
        help="Filled structure sequence curation TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_structure_model_inputs.tsv"),
        help="Output model-input manifest TSV path.",
    )
    parser.add_argument(
        "--package-dir",
        type=Path,
        default=Path("results/model_inputs/ls_viral_tcr_pmhc"),
        help="Output directory for ready AlphaFold 3 JSON and multichain FASTA files.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    model_inputs = build_structure_model_inputs(
        read_table(args.model_plan),
        read_table(args.sequence_requirements),
        read_table(args.sequence_fill_template),
    )
    model_inputs.to_csv(args.out, sep="\t", index=False)
    write_model_input_packages(model_inputs, args.package_dir)


def write_model_input_packages(model_inputs, package_dir: Path) -> None:
    alphafold3_dir = package_dir / "alphafold3"
    fasta_dir = package_dir / "fasta"
    _clear_generated_files(alphafold3_dir, "*.json")
    _clear_generated_files(fasta_dir, "*.fasta")

    for row in model_inputs.to_dict("records"):
        if row["model_input_status"] != "ready":
            continue

        (package_dir / row["alphafold3_json"]).write_text(
            json.dumps(alphafold3_model_input(row), indent=2) + "\n",
            encoding="utf-8",
        )
        (package_dir / row["multichain_fasta"]).write_text(
            multichain_fasta_model_input(row),
            encoding="utf-8",
        )


def _clear_generated_files(directory: Path, pattern: str) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    for path in directory.glob(pattern):
        if path.is_file():
            path.unlink()


if __name__ == "__main__":
    main()
