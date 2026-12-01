"""Score Deng/Vilar bulk beta chains against the recurrent LS beta atlas."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from tcrmimicry.deng import (
    DENG_TCR_BETA_COLUMNS,
    build_deng_beta_atlas,
    build_deng_beta_atlas_sample_burden,
    build_deng_vdjdb_viral_beta_reference,
)
from tcrmimicry.figures import (
    plot_deng_beta_atlas_sample_burden,
    save_deng_beta_atlas_sample_burden_figure,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--deng-betas",
        type=Path,
        default=Path("data/processed/deng_tcr_beta.tsv"),
        help="Normalized Deng/Vilar productive beta rows.",
    )
    parser.add_argument(
        "--samples",
        type=Path,
        default=Path("data/processed/deng_samples.tsv"),
        help="Deng/Vilar sample inventory.",
    )
    parser.add_argument(
        "--beta-groups",
        type=Path,
        default=Path("results/tables/ls_recurrent_viral_beta_group_summary.tsv"),
        help="Epitope-specific recurrent LS beta groups.",
    )
    parser.add_argument(
        "--viral-tcrs",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Normalized public viral TCR reference rows.",
    )
    parser.add_argument(
        "--chunksize",
        type=int,
        default=1_000_000,
        help="Rows per streaming chunk.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_sample_burden.tsv"),
        help="Output TSV path for Deng/Vilar per-sample exact beta burdens.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/deng_beta_atlas_sample_burden.png"),
        help="Output PNG path for the Deng/Vilar exact beta burden plot.",
    )
    args = parser.parse_args()

    beta_atlas = build_deng_beta_atlas(read_table(args.beta_groups))
    viral_reference = build_deng_vdjdb_viral_beta_reference(read_table(args.viral_tcrs))
    deng_chunks = pd.read_csv(
        args.deng_betas,
        sep="\t",
        usecols=list(DENG_TCR_BETA_COLUMNS),
        chunksize=args.chunksize,
    )
    burden = build_deng_beta_atlas_sample_burden(
        deng_betas=deng_chunks,
        samples=read_table(args.samples),
        beta_atlas=beta_atlas,
        viral_beta_reference=viral_reference,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    burden.to_csv(args.out, sep="\t", index=False)

    figure = plot_deng_beta_atlas_sample_burden(burden)
    save_deng_beta_atlas_sample_burden_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
