"""Build matched wrong-pMHC Boltz decoys for Deng-supported pairs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import (
    boltz_structure_payload,
    build_boltz_decoy_batch,
    build_deng_priority_boltz_decoy_pairs,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--native-batch",
        type=Path,
        default=Path("results/tables/deng_boltz_append_batch.tsv"),
        help="Native Deng-prioritized Boltz manifest TSV.",
    )
    parser.add_argument(
        "--model-inputs",
        type=Path,
        default=Path("results/tables/ls_viral_structure_model_inputs.tsv"),
        help="Full LS-vs-viral structure model input TSV with sequences.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_boltz_decoy_batch.tsv"),
        help="Output Deng Boltz decoy manifest TSV.",
    )
    parser.add_argument(
        "--package-dir",
        type=Path,
        default=Path("results/model_inputs/ls_viral_tcr_pmhc"),
        help="Output directory for ready Boltz JSON payloads.",
    )
    parser.add_argument(
        "--max-decoys-per-source",
        type=int,
        default=2,
        help="Maximum matched pMHC decoys per source TCR.",
    )
    parser.add_argument(
        "--max-peptide-length-delta",
        type=int,
        default=1,
        help="Maximum absolute peptide-length delta for a matched pMHC decoy.",
    )
    args = parser.parse_args()

    decoy_pairs = build_deng_priority_boltz_decoy_pairs(read_table(args.native_batch))
    batch = build_boltz_decoy_batch(
        decoy_pairs,
        read_table(args.model_inputs),
        max_decoys_per_source=args.max_decoys_per_source,
        max_peptide_length_delta=args.max_peptide_length_delta,
        batch_name="deng_boltz_decoy",
        boltz_json_dir="boltz_deng_decoy",
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    batch.to_csv(args.out, sep="\t", index=False)
    write_deng_boltz_decoy_payloads(batch, args.package_dir)


def write_deng_boltz_decoy_payloads(batch, package_dir: Path) -> None:
    boltz_dir = package_dir / "boltz_deng_decoy"
    _clear_generated_files(boltz_dir, "*.json")

    for row in batch.to_dict("records"):
        (package_dir / row["boltz_json"]).write_text(
            json.dumps(boltz_structure_payload(row), indent=2) + "\n",
            encoding="utf-8",
        )


def _clear_generated_files(directory: Path, pattern: str) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    for path in directory.glob(pattern):
        if path.is_file():
            path.unlink()


if __name__ == "__main__":
    main()
