"""Build enFoldX AlphaFold 3 MSA inputs for top Boltz candidates."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from tcrmimicry.enfoldx import (
    build_enfoldx_msa_chain_map,
    enfoldx_msa_af3_payload,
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
        "--out-dir",
        type=Path,
        default=Path("results/model_inputs/enfoldx/ls_viral_top_boltz_msa"),
        help="Output directory for single-chain AlphaFold 3 MSA JSON files.",
    )
    parser.add_argument(
        "--out-chain-map",
        type=Path,
        default=None,
        help="Output enFoldX chain ID to sequence map. Defaults inside --out-dir.",
    )
    args = parser.parse_args()

    chain_map = build_enfoldx_msa_chain_map(read_table(args.csv))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    _clear_generated_json(args.out_dir)

    chain_map_path = args.out_chain_map or args.out_dir / "chain_ids_to_sequences.txt"
    chain_map_path.parent.mkdir(parents=True, exist_ok=True)
    chain_map.to_csv(chain_map_path, sep="\t", index=False)

    for row in chain_map.to_dict("records"):
        payload = enfoldx_msa_af3_payload(row["ID"], row["SEQ"])
        (args.out_dir / f"{row['ID']}.json").write_text(
            json.dumps(payload, indent=2) + "\n",
            encoding="utf-8",
        )


def _clear_generated_json(directory: Path) -> None:
    for path in directory.glob("*.json"):
        if path.is_file():
            path.unlink()


if __name__ == "__main__":
    main()
