"""Build the normalized Lynch syndrome TCR manifest."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.ls_supplements import (
    build_canonical_manifest,
    build_epitopes,
    build_validated_tcrs,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/supplements/duzagac_2026"),
        help="Directory containing LS supplement workbooks.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/ls_manifest.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    epitopes = build_epitopes(args.raw_dir)
    validated_tcrs = build_validated_tcrs(args.raw_dir, epitopes)
    build_canonical_manifest(validated_tcrs).to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()

