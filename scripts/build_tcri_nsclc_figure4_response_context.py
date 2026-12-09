"""Join TCRi Figure 4 NSCLC MANA/ViraFEST clonotypes to H5AD response labels."""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad

from tcrmimicry.io import read_table
from tcrmimicry.tcri import (
    build_tcri_figure4_cell_context,
    build_tcri_figure4_patient_summary,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--h5ad",
        type=Path,
        default=Path("data/raw/zenodo/tcri/21723747/smith_chkpt.h5ad"),
        help="Extracted TCRi smith_chkpt.h5ad file.",
    )
    parser.add_argument(
        "--figure4-clonotypes",
        type=Path,
        default=Path("data/processed/tcri_nsclc_figure4_clonotypes.tsv"),
        help="Normalized TCRi Figure 4 MANA/ViraFEST clonotype TSV.",
    )
    parser.add_argument(
        "--cell-context-out",
        type=Path,
        default=Path("data/processed/tcri_nsclc_figure4_cell_context.tsv"),
        help="Output TSV path for Figure 4 antigen rows joined to H5AD cells.",
    )
    parser.add_argument(
        "--patient-summary-out",
        type=Path,
        default=Path("results/tables/tcri_nsclc_figure4_patient_summary.tsv"),
        help="Output TSV path for per-patient Figure 4 response context.",
    )
    args = parser.parse_args()

    h5ad = ad.read_h5ad(args.h5ad, backed="r")
    cell_context = build_tcri_figure4_cell_context(
        figure4_clonotypes=read_table(args.figure4_clonotypes),
        h5ad_obs=h5ad.obs,
    )
    patient_summary = build_tcri_figure4_patient_summary(
        figure4_clonotypes=read_table(args.figure4_clonotypes),
        cell_context=cell_context,
    )

    args.cell_context_out.parent.mkdir(parents=True, exist_ok=True)
    args.patient_summary_out.parent.mkdir(parents=True, exist_ok=True)
    cell_context.to_csv(args.cell_context_out, sep="\t", index=False)
    patient_summary.to_csv(args.patient_summary_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
