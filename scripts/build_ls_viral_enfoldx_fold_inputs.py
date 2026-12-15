"""Build enFoldX full-complex AlphaFold 3 fold inputs from AF3 MSA outputs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from tcrmimicry.enfoldx import (
    DEFAULT_ENFOLDX_AF3_SEEDS,
    build_enfoldx_fold_input_status,
    enfoldx_fold_af3_payload,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--csv",
        type=Path,
        default=Path("results/model_inputs/enfoldx/ls_viral_top_boltz.csv"),
        help="Final enFoldX complex CSV with full-length TRA/TRB chains.",
    )
    parser.add_argument(
        "--chain-map",
        type=Path,
        default=Path(
            "results/model_inputs/enfoldx/ls_viral_top_boltz_msa/"
            "chain_ids_to_sequences.txt"
        ),
        help="enFoldX MSA ID to sequence map.",
    )
    parser.add_argument(
        "--msa-output-dir",
        type=Path,
        default=Path("results/model_inputs/enfoldx/ls_viral_top_boltz_msa_outputs"),
        help="Directory containing AF3 MSA output subdirectories.",
    )
    parser.add_argument(
        "--out-status",
        type=Path,
        default=Path("results/tables/ls_viral_enfoldx_top_boltz_fold_input_status.tsv"),
        help="Output fold-input readiness table.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/model_inputs/enfoldx/ls_viral_top_boltz_fold"),
        help="Output directory for full-complex AlphaFold 3 fold JSON files.",
    )
    parser.add_argument(
        "--model-seeds",
        default=",".join(str(seed) for seed in DEFAULT_ENFOLDX_AF3_SEEDS),
        help="Comma-separated AF3 model seeds for each fold JSON.",
    )
    args = parser.parse_args()

    complexes = read_table(args.csv)
    chain_map = pd.read_csv(args.chain_map, sep="\t")
    available_msa_ids = _available_msa_ids(args.msa_output_dir)
    status = build_enfoldx_fold_input_status(
        complexes,
        chain_map,
        available_msa_ids,
    )

    args.out_status.parent.mkdir(parents=True, exist_ok=True)
    status.to_csv(args.out_status, sep="\t", index=False)

    ready = status.loc[status["fold_input_ready"].fillna(False)]
    if ready.empty:
        return

    args.out_dir.mkdir(parents=True, exist_ok=True)
    _clear_generated_json(args.out_dir)

    complexes_by_id = {
        str(row["complex_id"]): row for row in complexes.to_dict("records")
    }
    model_seeds = [int(seed) for seed in args.model_seeds.split(",") if seed]
    for status_row in ready.to_dict("records"):
        complex_row = complexes_by_id[str(status_row["complex_id"])]
        payload = enfoldx_fold_af3_payload(
            complex_row,
            alpha_msa=_read_msa(args.msa_output_dir, status_row["alpha_msa_id"]),
            beta_msa=_read_msa(args.msa_output_dir, status_row["beta_msa_id"]),
            mhc_msa=_read_msa(args.msa_output_dir, status_row["mhc_msa_id"]),
            model_seeds=model_seeds,
        )
        (args.out_dir / status_row["fold_json"]).write_text(
            json.dumps(payload, indent=2) + "\n",
            encoding="utf-8",
        )


def _available_msa_ids(msa_output_dir: Path) -> set[str]:
    if not msa_output_dir.exists():
        return set()

    return {
        path.name
        for path in msa_output_dir.iterdir()
        if path.is_dir() and (path / f"{path.name}_data.json").is_file()
    }


def _read_msa(msa_output_dir: Path, chain_id: str) -> dict[str, object]:
    payload = json.loads(
        (msa_output_dir / chain_id / f"{chain_id}_data.json").read_text(
            encoding="utf-8",
        )
    )
    protein = payload["sequences"][0]["protein"]
    return {
        "sequence": protein["sequence"],
        "unpairedMsa": protein.get("unpairedMsa", ""),
        "templates": protein.get("templates", []),
    }


def _clear_generated_json(directory: Path) -> None:
    for path in directory.glob("*.json"):
        if path.is_file():
            path.unlink()


if __name__ == "__main__":
    main()
