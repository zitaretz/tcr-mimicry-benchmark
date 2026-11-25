"""Build the normalized Lynch syndrome TCR manifest."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from tcrmimicry.schema import CANONICAL_TCR_COLUMNS


def build_empty_manifest() -> pd.DataFrame:
    """Return an empty manifest with the canonical project schema."""
    return pd.DataFrame(columns=CANONICAL_TCR_COLUMNS)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/ls_manifest.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    build_empty_manifest().to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()

