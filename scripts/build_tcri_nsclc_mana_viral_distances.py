"""Compare TCRi NSCLC MANA beta chains with same-patient viral beta chains."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    plot_tcri_nsclc_mana_viral_distance_null,
    plot_tcri_nsclc_mana_viral_distances,
    save_tcri_nsclc_mana_viral_distance_figure,
    save_tcri_nsclc_mana_viral_distance_null_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.tcri import (
    build_tcri_mana_viral_distance_null,
    build_tcri_mana_viral_distance_null_summary,
    build_tcri_mana_viral_distances,
    build_tcri_mana_viral_patient_summary,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--cell-context",
        type=Path,
        default=Path("data/processed/tcri_nsclc_figure4_cell_context.tsv"),
        help="TCRi Figure 4 antigen rows joined to H5AD cells.",
    )
    parser.add_argument(
        "--patient-summary",
        type=Path,
        default=Path("results/tables/tcri_nsclc_figure4_patient_summary.tsv"),
        help="Per-patient TCRi Figure 4 response context.",
    )
    parser.add_argument(
        "--distances-out",
        type=Path,
        default=Path("results/tables/tcri_nsclc_mana_viral_distances.tsv"),
        help="Output TSV path for MANA-to-nearest-viral beta-chain distances.",
    )
    parser.add_argument(
        "--patient-distance-out",
        type=Path,
        default=Path("results/tables/tcri_nsclc_mana_viral_patient_summary.tsv"),
        help="Output TSV path for per-patient MANA-to-viral distance summaries.",
    )
    parser.add_argument(
        "--null-out",
        type=Path,
        default=Path("results/tables/tcri_nsclc_mana_viral_distance_null.tsv"),
        help="Output TSV path for the cross-patient viral beta-chain null.",
    )
    parser.add_argument(
        "--null-summary-out",
        type=Path,
        default=Path("results/tables/tcri_nsclc_mana_viral_distance_null_summary.tsv"),
        help="Output TSV path for the observed-vs-null distance summary.",
    )
    parser.add_argument(
        "--figure-out",
        type=Path,
        default=Path("results/figures/tcri_nsclc_mana_viral_distances.png"),
        help="Output PNG path for the MANA-to-viral response-context figure.",
    )
    parser.add_argument(
        "--null-figure-out",
        type=Path,
        default=Path("results/figures/tcri_nsclc_mana_viral_distance_null.png"),
        help="Output PNG path for the MANA-to-viral cross-patient null figure.",
    )
    parser.add_argument(
        "--null-iterations",
        type=int,
        default=1000,
        help="Number of cross-patient null iterations.",
    )
    parser.add_argument(
        "--random-seed",
        type=int,
        default=1,
        help="Random seed for cross-patient null draws.",
    )
    args = parser.parse_args()

    cell_context = read_table(args.cell_context)
    distances = build_tcri_mana_viral_distances(
        cell_context=cell_context,
    )
    patient_distances = build_tcri_mana_viral_patient_summary(
        patient_summary=read_table(args.patient_summary),
        distances=distances,
    )
    distance_null = build_tcri_mana_viral_distance_null(
        cell_context=cell_context,
        iterations=args.null_iterations,
        random_seed=args.random_seed,
    )
    null_summary = build_tcri_mana_viral_distance_null_summary(
        distances=distances,
        distance_null=distance_null,
    )

    args.distances_out.parent.mkdir(parents=True, exist_ok=True)
    args.patient_distance_out.parent.mkdir(parents=True, exist_ok=True)
    args.null_out.parent.mkdir(parents=True, exist_ok=True)
    args.null_summary_out.parent.mkdir(parents=True, exist_ok=True)
    distances.to_csv(args.distances_out, sep="\t", index=False)
    patient_distances.to_csv(args.patient_distance_out, sep="\t", index=False)
    distance_null.to_csv(args.null_out, sep="\t", index=False)
    null_summary.to_csv(args.null_summary_out, sep="\t", index=False)

    figure = plot_tcri_nsclc_mana_viral_distances(distances, patient_distances)
    save_tcri_nsclc_mana_viral_distance_figure(figure, args.figure_out)
    null_figure = plot_tcri_nsclc_mana_viral_distance_null(
        distance_null,
        null_summary,
    )
    save_tcri_nsclc_mana_viral_distance_null_figure(
        null_figure,
        args.null_figure_out,
    )


if __name__ == "__main__":
    main()
