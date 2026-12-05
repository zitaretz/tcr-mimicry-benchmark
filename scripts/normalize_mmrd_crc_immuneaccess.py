"""Normalize public MMRd CRC immuneACCESS TCRB TSVs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.mmrd_crc import normalize_immuneaccess_tcrb_files


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/immuneaccess/mmrd_crc"),
        help="Directory containing downloaded per-sample immuneACCESS TSV or TSV.GZ files.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/mmrd_crc_tcr_beta.tsv"),
        help="Output normalized productive TCR-beta TSV.",
    )
    args = parser.parse_args()

    paths = []
    if args.raw_dir.exists():
        paths = [*args.raw_dir.glob("*.tsv"), *args.raw_dir.glob("*.tsv.gz")]
    normalized = normalize_immuneaccess_tcrb_files(paths)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    normalized.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
