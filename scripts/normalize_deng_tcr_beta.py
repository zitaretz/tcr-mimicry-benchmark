"""Normalize Deng/Vilar Adaptive immunoSEQ TCRB TSVs from the cached ZIP."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import write_normalized_archive


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--archive",
        type=Path,
        default=Path("data/raw/deng_2025/AB-TCR_ALL_277_samples.zip"),
        help="Cached Deng/Vilar Zenodo ZIP archive.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/deng_tcr_beta.tsv"),
        help="Output normalized productive TCR beta TSV.",
    )
    args = parser.parse_args()

    write_normalized_archive(args.archive, args.out)


if __name__ == "__main__":
    main()
