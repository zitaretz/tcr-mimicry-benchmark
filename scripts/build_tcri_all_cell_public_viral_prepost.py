"""Overlay all measured pre/post TCRi beta chains with public viral TCRs."""

from __future__ import annotations

import argparse
import shutil
import tarfile
import tempfile
from pathlib import Path

import anndata as ad
import pandas as pd

from tcrmimicry.figures import (
    plot_tcri_all_cell_public_viral_rarefaction,
    save_tcri_all_cell_public_viral_prepost_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.tcri import (
    build_tcri_all_cell_clones,
    build_tcri_all_cell_public_viral_overlay,
    build_tcri_all_cell_public_viral_rarefaction,
    build_tcri_all_cell_public_viral_summary,
)

TCRI_PREPOST_H5AD_MEMBERS = {
    "yost_melanoma": "tcri_deposit/data/h5ad/yost_adata.h5ad",
    "zhang_icb": "tcri_deposit/data/h5ad/zhang_adata.h5ad",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--archive",
        type=Path,
        default=Path("data/raw/zenodo/tcri/21723747/tcri_deposit.tar.gz"),
        help="Local TCRi Zenodo deposit tarball.",
    )
    parser.add_argument(
        "--h5ad-cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "tcri_prepost_h5ad",
        help="Scratch directory for H5AD members extracted from the tarball.",
    )
    parser.add_argument(
        "--viral-tcrs",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Public viral TCR reference table.",
    )
    parser.add_argument(
        "--max-cdr3b-edit-distance",
        type=int,
        default=0,
        help="Largest beta-chain edit distance to call a public viral neighbor.",
    )
    parser.add_argument(
        "--clones-out",
        type=Path,
        default=Path("data/processed/tcri_all_cell_beta_clones.tsv"),
        help="Output TSV path for all measured beta-chain cell counts.",
    )
    parser.add_argument(
        "--overlay-out",
        type=Path,
        default=Path("results/tables/tcri_all_cell_public_viral_overlay.tsv"),
        help="Output TSV path for the all-cell public viral overlay.",
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path("results/tables/tcri_all_cell_public_viral_summary.tsv"),
        help="Output TSV path for per-patient viral burden and diversity.",
    )
    parser.add_argument(
        "--rarefaction-depth",
        type=int,
        default=100,
        help="Number of cells to sample per patient/timepoint rarefaction draw.",
    )
    parser.add_argument(
        "--rarefaction-iterations",
        type=int,
        default=200,
        help="Number of equal-depth resamples per patient/timepoint.",
    )
    parser.add_argument(
        "--rarefaction-seed",
        type=int,
        default=1,
        help="Random seed for deterministic rarefaction draws.",
    )
    parser.add_argument(
        "--rarefaction-out",
        type=Path,
        default=Path("results/tables/tcri_all_cell_public_viral_rarefaction.tsv"),
        help="Output TSV path for rarefied per-patient viral burden and diversity.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/tcri_all_cell_public_viral_prepost.png"),
        help="Output PNG path for the rarefied all-cell pre/post figure.",
    )
    args = parser.parse_args()

    clones = pd.concat(
        [
            build_tcri_all_cell_clones(
                h5ad_obs=_read_h5ad_obs(
                    _extract_archive_member(
                        archive=args.archive,
                        member_path=member_path,
                        dataset_id=dataset_id,
                        out_dir=args.h5ad_cache_dir,
                    )
                ),
                dataset_id=dataset_id,
            )
            for dataset_id, member_path in TCRI_PREPOST_H5AD_MEMBERS.items()
        ],
        ignore_index=True,
    )
    overlay = build_tcri_all_cell_public_viral_overlay(
        all_cell_clones=clones,
        viral_tcrs=read_table(args.viral_tcrs),
        max_cdr3b_edit_distance=args.max_cdr3b_edit_distance,
    )
    summary = build_tcri_all_cell_public_viral_summary(overlay)
    rarefaction = build_tcri_all_cell_public_viral_rarefaction(
        overlay,
        rarefaction_depth=args.rarefaction_depth,
        iterations=args.rarefaction_iterations,
        random_seed=args.rarefaction_seed,
    )
    figure = plot_tcri_all_cell_public_viral_rarefaction(rarefaction)

    args.clones_out.parent.mkdir(parents=True, exist_ok=True)
    args.overlay_out.parent.mkdir(parents=True, exist_ok=True)
    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    args.rarefaction_out.parent.mkdir(parents=True, exist_ok=True)
    clones.to_csv(args.clones_out, sep="\t", index=False)
    overlay.to_csv(args.overlay_out, sep="\t", index=False)
    summary.to_csv(args.summary_out, sep="\t", index=False)
    rarefaction.to_csv(args.rarefaction_out, sep="\t", index=False)
    save_tcri_all_cell_public_viral_prepost_figure(figure, args.figure_out)


def _extract_archive_member(
    archive: Path,
    member_path: str,
    dataset_id: str,
    out_dir: Path,
) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    target = out_dir / f"{dataset_id}.h5ad"
    with tarfile.open(archive) as tar:
        member = tar.getmember(member_path)
        if target.exists() and target.stat().st_size == member.size:
            return target
        with tar.extractfile(member) as source, target.open("wb") as dest:
            if source is None:
                raise FileNotFoundError(member_path)
            shutil.copyfileobj(source, dest)
    return target


def _read_h5ad_obs(path: Path) -> pd.DataFrame:
    h5ad = ad.read_h5ad(path, backed="r")
    try:
        return h5ad.obs.copy()
    finally:
        h5ad.file.close()


if __name__ == "__main__":
    main()
