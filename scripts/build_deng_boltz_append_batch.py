"""Build Boltz payloads for Deng-supported LS-vs-viral priority candidates."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import (
    boltz_structure_payload,
    build_deng_priority_boltz_batch,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--priority-queue",
        type=Path,
        default=Path("results/tables/deng_structure_priority_queue.tsv"),
        help="Deng-supported LS-vs-viral structure priority queue.",
    )
    parser.add_argument(
        "--ready-model-inputs",
        type=Path,
        default=Path("results/tables/ls_viral_ready_model_inputs.tsv"),
        help="Structure-ready LS-vs-viral model inputs.",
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
        default=Path("results/tables/deng_boltz_append_batch.tsv"),
        help="Output Deng priority Boltz manifest TSV.",
    )
    parser.add_argument(
        "--package-dir",
        type=Path,
        default=Path("results/model_inputs/ls_viral_tcr_pmhc"),
        help="Output directory for ready Boltz JSON payloads.",
    )
    parser.add_argument(
        "--max-non-cmv",
        type=int,
        default=1,
        help="Maximum ready non-CMV candidate pairs to include.",
    )
    parser.add_argument(
        "--max-public-cmv",
        type=int,
        default=2,
        help="Maximum ready public-CMV control pairs to include.",
    )
    args = parser.parse_args()

    model_inputs = read_table(args.model_inputs)
    batch = build_deng_priority_boltz_batch(
        read_table(args.priority_queue),
        read_table(args.ready_model_inputs),
        model_inputs,
        max_non_cmv=args.max_non_cmv,
        max_public_cmv=args.max_public_cmv,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    batch.to_csv(args.out, sep="\t", index=False)
    payload_rows = batch.loc[:, ["model_input_id", "boltz_json"]].merge(
        model_inputs,
        on="model_input_id",
        how="inner",
    )
    write_deng_priority_boltz_payloads(payload_rows, args.package_dir)


def write_deng_priority_boltz_payloads(batch, package_dir: Path) -> None:
    boltz_dir = package_dir / "boltz_deng_priority"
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
