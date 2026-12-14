"""Build enFoldX handoff tables for top Boltz-supported LS-vs-viral pairs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.enfoldx import (
    build_enfoldx_stitchr_input,
    build_enfoldx_top_boltz_manifest,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--evidence-atlas",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_evidence_atlas.tsv"),
        help="Ranked LS/viral Boltz evidence atlas TSV.",
    )
    parser.add_argument(
        "--first-cross-dock-batch",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_cross_dock_batch.tsv"),
        help="First-batch observed cross-dock Boltz manifest TSV.",
    )
    parser.add_argument(
        "--deng-cross-dock-batch",
        type=Path,
        default=Path("results/tables/deng_boltz_cross_dock_batch.tsv"),
        help="Deng observed cross-dock Boltz manifest TSV.",
    )
    parser.add_argument(
        "--first-decoy-batch",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_batch.tsv"),
        help="First-batch wrong-pMHC Boltz decoy manifest TSV.",
    )
    parser.add_argument(
        "--deng-decoy-batch",
        type=Path,
        default=Path("results/tables/deng_boltz_decoy_batch.tsv"),
        help="Deng wrong-pMHC Boltz decoy manifest TSV.",
    )
    parser.add_argument(
        "--out-manifest",
        type=Path,
        default=Path("results/tables/ls_viral_enfoldx_top_boltz_manifest.tsv"),
        help="Output top-candidate enFoldX handoff manifest TSV.",
    )
    parser.add_argument(
        "--out-stitchr",
        type=Path,
        default=Path("results/tables/ls_viral_enfoldx_top_boltz_stitchr.tsv"),
        help="Output stitchr/thimble input template for the source TCRs.",
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=4,
        help="Number of observed-beats-decoys candidates to package.",
    )
    args = parser.parse_args()

    manifest = build_enfoldx_top_boltz_manifest(
        evidence_atlas=read_table(args.evidence_atlas),
        cross_dock_batches=[
            read_table(args.first_cross_dock_batch),
            read_table(args.deng_cross_dock_batch),
        ],
        decoy_batches=[
            read_table(args.first_decoy_batch),
            read_table(args.deng_decoy_batch),
        ],
        top_n=args.top_n,
    )
    stitchr_input = build_enfoldx_stitchr_input(manifest)

    args.out_manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(args.out_manifest, sep="\t", index=False)

    args.out_stitchr.parent.mkdir(parents=True, exist_ok=True)
    stitchr_input.to_csv(args.out_stitchr, sep="\t", index=False)


if __name__ == "__main__":
    main()
