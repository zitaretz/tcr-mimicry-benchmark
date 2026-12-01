"""Score Deng/Vilar beta chains with donor HLA-compatible LS matches."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from tcrmimicry.deng import (
    DENG_TCR_BETA_COLUMNS,
    build_deng_beta_atlas,
    build_deng_beta_atlas_hla_compatible_burden,
    build_deng_beta_atlas_hla_compatible_cohort_summary,
    build_deng_vdjdb_viral_beta_reference,
)
from tcrmimicry.figures import (
    plot_deng_beta_atlas_cohort_burden,
    save_deng_beta_atlas_cohort_burden_figure,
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
        "--metadata",
        type=Path,
        default=Path("data/processed/deng_sample_metadata.tsv"),
        help="Normalized Deng/Vilar Supplementary Data 12 metadata TSV.",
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
        default=Path("results/tables/deng_beta_atlas_hla_compatible_burden.tsv"),
        help="Output TSV path for HLA-compatible per-sample beta burdens.",
    )
    parser.add_argument(
        "--matches-out",
        type=Path,
        default=Path("results/tables/deng_beta_atlas_hla_matches.tsv"),
        help="Output TSV path for exact LS beta matches with donor HLA flags.",
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path(
            "results/tables/deng_beta_atlas_hla_compatible_cohort_summary.tsv"
        ),
        help="Output TSV path for HLA-compatible cohort summaries.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path(
            "results/figures/deng_beta_atlas_hla_compatible_cohort_burden.png"
        ),
        help="Output PNG path for the HLA-compatible beta burden plot.",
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

    burden, matches = build_deng_beta_atlas_hla_compatible_burden(
        deng_betas=deng_chunks,
        samples=read_table(args.samples),
        metadata=read_table(args.metadata),
        beta_atlas=beta_atlas,
        viral_beta_reference=viral_reference,
    )
    summary = build_deng_beta_atlas_hla_compatible_cohort_summary(burden)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.matches_out.parent.mkdir(parents=True, exist_ok=True)
    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    burden.to_csv(args.out, sep="\t", index=False)
    matches.to_csv(args.matches_out, sep="\t", index=False)
    summary.to_csv(args.summary_out, sep="\t", index=False)

    figure = plot_deng_beta_atlas_cohort_burden(
        burden,
        metric="hla_compatible_viral_neighbor_ls_beta_rows_per_million",
        ylabel="HLA-compatible exact viral-neighbor LS beta matches per million",
        title="HLA-compatible LS-viral beta burden by Deng/Vilar cohort status",
    )
    save_deng_beta_atlas_cohort_burden_figure(figure, args.figure_out)


if __name__ == "__main__":
    main()
