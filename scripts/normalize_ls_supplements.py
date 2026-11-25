"""Normalize priority Lynch syndrome supplement tables."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.ls_supplements import normalize_supplement_tables

OUTPUTS = {
    "epitopes": "ls_epitopes.tsv",
    "tcr_clonotypes": "ls_tcr_clonotypes.tsv",
    "tcr_overlap_evidence": "ls_tcr_overlap_evidence.tsv",
    "validated_tcrs": "ls_validated_tcrs.tsv",
    "ls_manifest": "ls_manifest.tsv",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/supplements/duzagac_2026"),
        help="Directory containing mmc3/mmc6/mmc7/mmc8 supplement workbooks.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("data/processed"),
        help="Directory for normalized TSV outputs.",
    )
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    tables = normalize_supplement_tables(args.raw_dir)

    for name, filename in OUTPUTS.items():
        tables[name].to_csv(args.out_dir / filename, sep="\t", index=False)


if __name__ == "__main__":
    main()
