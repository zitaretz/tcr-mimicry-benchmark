"""Smoke checks for rebuilt local outputs."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import pandas as pd

from tcrmimicry.io import read_table

PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"


@dataclass(frozen=True)
class RebuiltOutput:
    """One expected file from the local rebuild pipeline."""

    key: str
    path: Path
    kind: Literal["tsv", "png", "text"]
    min_rows: int = 1
    min_bytes: int = 1


EXPECTED_REBUILT_OUTPUTS = (
    RebuiltOutput("ls_epitopes", Path("data/processed/ls_epitopes.tsv"), "tsv"),
    RebuiltOutput("ls_tcr_clonotypes", Path("data/processed/ls_tcr_clonotypes.tsv"), "tsv"),
    RebuiltOutput(
        "ls_tcr_overlap_evidence",
        Path("data/processed/ls_tcr_overlap_evidence.tsv"),
        "tsv",
    ),
    RebuiltOutput("ls_validated_tcrs", Path("data/processed/ls_validated_tcrs.tsv"), "tsv"),
    RebuiltOutput("ls_manifest", Path("data/processed/ls_manifest.tsv"), "tsv"),
    RebuiltOutput("viral_tcrs", Path("data/processed/viral_tcrs.tsv"), "tsv"),
    RebuiltOutput(
        "ls_viral_exact_matches",
        Path("data/processed/ls_viral_exact_matches.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_peptide_similarity",
        Path("data/processed/ls_viral_peptide_similarity.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_neighbors",
        Path("data/processed/ls_viral_neighbors.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_neighbor_top_hits",
        Path("results/tables/ls_viral_neighbor_top_hits.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_neighbor_clone_summary",
        Path("results/tables/ls_viral_neighbor_clone_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_neighbor_viral_species_summary",
        Path("results/tables/ls_viral_neighbor_viral_species_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "neighbor_clone_cdr3b",
        Path("results/figures/neighbor_clone_cdr3b.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "neighbor_viral_species",
        Path("results/figures/neighbor_viral_species.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_neighbors",
        Path("data/processed/ls_recurrent_viral_neighbors.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_neighbor_clinical_summary",
        Path("results/tables/ls_recurrent_viral_neighbor_clinical_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_feature_enrichment",
        Path("results/tables/ls_recurrent_viral_feature_enrichment.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_feature_enrichment_figure",
        Path("results/figures/ls_recurrent_viral_feature_enrichment.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_neighbor_report",
        Path("results/reports/ls_recurrent_viral_neighbor_report.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_stratified_null",
        Path("results/tables/ls_recurrent_viral_stratified_null.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_stratified_null_figure",
        Path("results/figures/ls_recurrent_viral_stratified_null.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_stratified_null_report",
        Path("results/reports/ls_recurrent_viral_stratified_null.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_beta_group_summary",
        Path("results/tables/ls_recurrent_viral_beta_group_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_beta_group_feature_enrichment",
        Path("results/tables/ls_recurrent_viral_beta_group_feature_enrichment.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_beta_group_stratified_null",
        Path("results/tables/ls_recurrent_viral_beta_group_stratified_null.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_beta_group_stratified_null_figure",
        Path("results/figures/ls_recurrent_viral_beta_group_stratified_null.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_beta_group_report",
        Path("results/reports/ls_recurrent_viral_beta_group_report.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_target_summary",
        Path("results/tables/ls_recurrent_viral_target_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_target_summary_figure",
        Path("results/figures/ls_recurrent_viral_target_summary.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_target_summary_report",
        Path("results/reports/ls_recurrent_viral_target_summary.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_species_sensitivity",
        Path("results/tables/ls_recurrent_viral_species_sensitivity.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_species_sensitivity_figure",
        Path("results/figures/ls_recurrent_viral_species_sensitivity.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_species_sensitivity_report",
        Path("results/reports/ls_recurrent_viral_species_sensitivity.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_target_sensitivity",
        Path("results/tables/ls_recurrent_viral_target_sensitivity.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_target_sensitivity_figure",
        Path("results/figures/ls_recurrent_viral_target_sensitivity.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_target_sensitivity_report",
        Path("results/reports/ls_recurrent_viral_target_sensitivity.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_epitope_sensitivity",
        Path("results/tables/ls_recurrent_viral_epitope_sensitivity.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_epitope_sensitivity_figure",
        Path("results/figures/ls_recurrent_viral_epitope_sensitivity.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_epitope_sensitivity_report",
        Path("results/reports/ls_recurrent_viral_epitope_sensitivity.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_sample_burden",
        Path("results/tables/ls_recurrent_viral_sample_burden.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_sample_burden_figure",
        Path("results/figures/ls_recurrent_viral_sample_burden.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_sample_burden_report",
        Path("results/reports/ls_recurrent_viral_sample_burden.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_sample_sensitivity",
        Path("results/tables/ls_recurrent_viral_sample_sensitivity.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_feature_support",
        Path("results/tables/ls_recurrent_viral_feature_support.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_sample_sensitivity_figure",
        Path("results/figures/ls_recurrent_viral_sample_sensitivity.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_sample_sensitivity_report",
        Path("results/reports/ls_recurrent_viral_sample_sensitivity.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_vdjdb_sensitivity",
        Path("results/tables/ls_recurrent_viral_vdjdb_sensitivity.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_vdjdb_sensitivity_figure",
        Path("results/figures/ls_recurrent_viral_vdjdb_sensitivity.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_vdjdb_sensitivity_report",
        Path("results/reports/ls_recurrent_viral_vdjdb_sensitivity.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_endpoint_readiness",
        Path("results/tables/ls_recurrent_viral_endpoint_readiness.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_recurrent_viral_endpoint_readiness_report",
        Path("results/reports/ls_recurrent_viral_endpoint_readiness.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_recurrent_viral_robustness_dashboard",
        Path("results/figures/ls_recurrent_viral_robustness_dashboard.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_negative_controls",
        Path("data/processed/ls_viral_negative_controls.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_benchmark",
        Path("data/processed/ls_viral_benchmark.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_benchmark_features",
        Path("data/processed/ls_viral_benchmark_features.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_neighbor_signal",
        Path("results/tables/ls_viral_neighbor_signal.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_candidate_shortlist",
        Path("results/tables/ls_viral_candidate_shortlist.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_candidate_clinical_overlap",
        Path("results/tables/ls_viral_candidate_clinical_overlap.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_clinical_clone_summary",
        Path("results/tables/ls_viral_clinical_clone_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_clinical_group_summary",
        Path("results/tables/ls_viral_clinical_group_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_clinical_overlap",
        Path("results/reports/ls_viral_clinical_overlap.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_viral_clinical_clone_overlap",
        Path("results/figures/ls_viral_clinical_clone_overlap.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_structure_readiness",
        Path("results/tables/ls_viral_structure_readiness.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_structure_model_plan",
        Path("results/tables/ls_viral_structure_model_plan.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_structure_sequence_requirements",
        Path("results/tables/ls_viral_structure_sequence_requirements.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_structure_sequence_targets",
        Path("results/tables/ls_viral_structure_sequence_targets.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_tcr_variable_sequences",
        Path("results/tables/ls_viral_tcr_variable_sequences.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_structure_sequence_target_summary",
        Path("results/tables/ls_viral_structure_sequence_target_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_structure_sequence_fill_template",
        Path("results/tables/ls_viral_structure_sequence_fill_template.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_structure_model_inputs",
        Path("results/tables/ls_viral_structure_model_inputs.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_structure_model_input_summary",
        Path("results/tables/ls_viral_structure_model_input_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_ready_model_inputs",
        Path("results/tables/ls_viral_ready_model_inputs.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_blocked_model_inputs",
        Path("results/tables/ls_viral_blocked_model_inputs.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_ready_model_pairs",
        Path("results/tables/ls_viral_ready_model_pairs.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_top_ready_model_inputs",
        Path("results/tables/ls_viral_top_ready_model_inputs.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_first_structure_batch",
        Path("results/tables/ls_viral_first_structure_batch.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_cross_dock_batch",
        Path("results/tables/ls_viral_boltz_cross_dock_batch.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_batch",
        Path("results/tables/ls_viral_boltz_decoy_batch.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_submit_batch",
        Path("results/tables/ls_viral_boltz_decoy_submit_batch.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_run_summary",
        Path("results/tables/ls_viral_boltz_run_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_cross_dock_run_summary",
        Path("results/tables/ls_viral_boltz_cross_dock_run_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_run_summary",
        Path("results/tables/ls_viral_boltz_decoy_run_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_cross_dock_contact_summary",
        Path("results/tables/ls_viral_boltz_cross_dock_contact_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_null",
        Path("results/tables/ls_viral_boltz_decoy_null.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_null_figure",
        Path("results/figures/ls_viral_boltz_decoy_null.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_null_report",
        Path("results/reports/ls_viral_boltz_decoy_null.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_viral_boltz_rnf43_yfv_report",
        Path("results/reports/ls_viral_boltz_rnf43_yfv_report.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_viral_boltz_structure_atlas",
        Path("results/reports/ls_viral_boltz_structure_atlas.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_viral_structure_clinical_context",
        Path("results/tables/ls_viral_structure_clinical_context.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_clinical_context",
        Path("results/tables/ls_viral_boltz_decoy_clinical_context.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_clinical_context_figure",
        Path("results/figures/ls_viral_boltz_decoy_clinical_context.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_clinical_context_report",
        Path("results/reports/ls_viral_boltz_decoy_clinical_context.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_clone_clinical_context",
        Path("results/tables/ls_viral_boltz_decoy_clone_clinical_context.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_clone_clinical_context_figure",
        Path("results/figures/ls_viral_boltz_decoy_clone_clinical_context.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_boltz_decoy_clone_clinical_context_report",
        Path("results/reports/ls_viral_boltz_decoy_clone_clinical_context.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_viral_unified_boltz_decoy_clinical_context",
        Path("results/tables/ls_viral_unified_boltz_decoy_clinical_context.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_unified_boltz_decoy_clone_clinical_context",
        Path("results/tables/ls_viral_unified_boltz_decoy_clone_clinical_context.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_unified_boltz_clone_decisions",
        Path("results/tables/ls_viral_unified_boltz_clone_decisions.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_unified_boltz_decoy_null",
        Path("results/tables/ls_viral_unified_boltz_decoy_null.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_boltz_evidence_atlas",
        Path("results/tables/ls_viral_boltz_evidence_atlas.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_unified_boltz_decoy_clinical_context_figure",
        Path("results/figures/ls_viral_unified_boltz_decoy_clinical_context.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_unified_boltz_decoy_clone_clinical_context_figure",
        Path("results/figures/ls_viral_unified_boltz_decoy_clone_clinical_context.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_unified_boltz_clone_decisions_figure",
        Path("results/figures/ls_viral_unified_boltz_clone_decisions.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_unified_boltz_decoy_null_figure",
        Path("results/figures/ls_viral_unified_boltz_decoy_null.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_unified_boltz_decoy_clinical_context_report",
        Path("results/reports/ls_viral_unified_boltz_decoy_clinical_context.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_viral_unified_boltz_decoy_clone_clinical_context_report",
        Path("results/reports/ls_viral_unified_boltz_decoy_clone_clinical_context.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_viral_boltz_evidence_atlas_report",
        Path("results/reports/ls_viral_boltz_evidence_atlas.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_viral_enfoldx_top_boltz_manifest",
        Path("results/tables/ls_viral_enfoldx_top_boltz_manifest.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_enfoldx_top_boltz_stitchr",
        Path("results/tables/ls_viral_enfoldx_top_boltz_stitchr.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_enfoldx_top_boltz_full_length_status",
        Path("results/tables/ls_viral_enfoldx_top_boltz_full_length_status.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_enfoldx_top_boltz_fold_input_status",
        Path("results/tables/ls_viral_enfoldx_top_boltz_fold_input_status.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_clinical_source_enrichment",
        Path("results/tables/ls_viral_clinical_source_enrichment.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_clinical_source_enrichment_figure",
        Path("results/figures/ls_viral_clinical_source_enrichment.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_clinical_source_enrichment_report",
        Path("results/reports/ls_viral_clinical_source_enrichment.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "ls_viral_clinical_signal_dashboard",
        Path("results/figures/ls_viral_clinical_signal_dashboard.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "model_input_status",
        Path("results/figures/model_input_status.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_tcr_germline_targets",
        Path("results/tables/ls_viral_tcr_germline_targets.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_candidate_report",
        Path("results/tables/ls_viral_candidate_report.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_candidate_markdown",
        Path("results/reports/ls_viral_candidate_report.md"),
        "text",
        min_bytes=500,
    ),
    RebuiltOutput(
        "candidate_shortlist",
        Path("results/figures/candidate_shortlist.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "ls_viral_baseline_scores",
        Path("data/processed/ls_viral_baseline_scores.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "known_crossreactive_pair_scores",
        Path("data/processed/known_crossreactive_pair_scores.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_benchmark_clone_summary",
        Path("results/tables/ls_viral_benchmark_clone_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_benchmark_hla_summary",
        Path("results/tables/ls_viral_benchmark_hla_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_benchmark_viral_species_summary",
        Path("results/tables/ls_viral_benchmark_viral_species_summary.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_benchmark_peptide_quantiles",
        Path("results/tables/ls_viral_benchmark_peptide_quantiles.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_baseline_metrics",
        Path("results/tables/ls_viral_baseline_metrics.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_report_overview",
        Path("results/tables/ls_viral_report_overview.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_report_positive_clones",
        Path("results/tables/ls_viral_report_positive_clones.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_report_positive_viral_species",
        Path("results/tables/ls_viral_report_positive_viral_species.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "ls_viral_report_baseline_leaderboard",
        Path("results/tables/ls_viral_report_baseline_leaderboard.tsv"),
        "tsv",
    ),
    RebuiltOutput(
        "positive_clones",
        Path("results/figures/positive_clones.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "positive_viral_species",
        Path("results/figures/positive_viral_species.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "baseline_leaderboard",
        Path("results/figures/baseline_leaderboard.png"),
        "png",
        min_bytes=1_000,
    ),
    RebuiltOutput(
        "known_crossreactive_pairs",
        Path("results/figures/known_crossreactive_pairs.png"),
        "png",
        min_bytes=1_000,
    ),
)

OUTPUT_CHECK_COLUMNS = ("key", "path", "kind", "rows", "bytes")


def check_rebuilt_outputs(
    root: Path,
    outputs: tuple[RebuiltOutput, ...] = EXPECTED_REBUILT_OUTPUTS,
) -> pd.DataFrame:
    """Check that rebuilt TSVs and PNGs are present and nonempty."""
    rows = []
    errors = []

    for output in outputs:
        row, error = _check_output(root, output)
        rows.append(row)
        if error:
            errors.append(error)

    if errors:
        raise ValueError("Output smoke checks failed:\n- " + "\n- ".join(errors))

    summary = pd.DataFrame(rows, columns=OUTPUT_CHECK_COLUMNS)
    summary["rows"] = summary["rows"].astype("Int64")
    return summary


def _check_output(root: Path, output: RebuiltOutput) -> tuple[dict[str, object], str]:
    path = root / output.path
    row: dict[str, object] = {
        "key": output.key,
        "path": output.path.as_posix(),
        "kind": output.kind,
        "rows": None,
        "bytes": 0,
    }

    if not path.exists():
        return row, f"{output.key}: missing {output.path}"

    byte_size = path.stat().st_size
    row["bytes"] = byte_size
    if byte_size < output.min_bytes:
        return row, f"{output.key}: expected at least {output.min_bytes} bytes"

    if output.kind == "png":
        if path.read_bytes()[: len(PNG_SIGNATURE)] != PNG_SIGNATURE:
            return row, f"{output.key}: not a PNG file"

        return row, ""

    if output.kind == "text":
        try:
            path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError) as error:
            return row, f"{output.key}: could not read {output.path}: {error}"

        return row, ""

    try:
        table = read_table(path)
    except (OSError, UnicodeDecodeError, ValueError, pd.errors.ParserError) as error:
        return row, f"{output.key}: could not read {output.path}: {error}"

    row["rows"] = len(table)
    if len(table) < output.min_rows:
        return row, f"{output.key}: expected at least {output.min_rows} rows"

    return row, ""
