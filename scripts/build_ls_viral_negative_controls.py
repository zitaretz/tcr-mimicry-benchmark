"""Sample HLA-matched viral controls for LS validated TCRs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.matches import build_ls_viral_negative_controls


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
        "--ls-epitopes",
        type=Path,
        default=Path("data/processed/ls_epitopes.tsv"),
        help="Normalized LS epitope table.",
    )
    parser.add_argument(
        "--controls-per-clone",
        type=int,
        default=100,
        help="Maximum HLA-matched viral controls to sample for each LS TCR.",
    )
    parser.add_argument(
        "--random-state",
        type=int,
        default=13,
        help="Base random state for deterministic per-clone sampling.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/ls_viral_negative_controls.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    controls = build_ls_viral_negative_controls(
        read_table(args.ls_manifest),
        read_table(args.viral_tcrs),
        read_table(args.ls_epitopes),
        controls_per_clone=args.controls_per_clone,
        random_state=args.random_state,
    )
    controls.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
