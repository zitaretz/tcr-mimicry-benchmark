"""Build exact-match overlaps between LS validated TCRs and viral references."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.matches import build_ls_viral_exact_matches


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--ls-manifest",
        type=Path,
        default=Path("data/processed/ls_manifest.tsv"),
        help="Canonical LS validated TCR manifest.",
    )
    parser.add_argument(
        "--viral-tcrs",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Normalized viral TCR reference table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/ls_viral_exact_matches.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    matches = build_ls_viral_exact_matches(
        read_table(args.ls_manifest),
        read_table(args.viral_tcrs),
    )
    matches.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
