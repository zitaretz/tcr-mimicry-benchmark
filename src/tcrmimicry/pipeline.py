"""Script orchestration for local rebuilds."""

from __future__ import annotations

import subprocess
import sys
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

Runner = Callable[..., object]


@dataclass(frozen=True)
class PipelineStep:
    """One script in a rebuildable pipeline."""

    key: str
    description: str
    script: str


LOCAL_REBUILD_STEPS = (
    PipelineStep(
        key="normalize_ls_supplements",
        description="Normalize LS supplement tables",
        script="scripts/normalize_ls_supplements.py",
    ),
    PipelineStep(
        key="build_viral_tcr_references",
        description="Build normalized viral TCR references",
        script="scripts/build_viral_tcr_references.py",
    ),
    PipelineStep(
        key="build_ls_viral_exact_matches",
        description="Find exact LS-vs-viral CDR3-beta matches",
        script="scripts/build_ls_viral_exact_matches.py",
    ),
    PipelineStep(
        key="build_ls_viral_peptide_similarity",
        description="Score LS-vs-viral peptide similarity",
        script="scripts/build_ls_viral_peptide_similarity.py",
    ),
    PipelineStep(
        key="build_ls_viral_neighbors",
        description="Find nearest HLA-matched viral CDR3-beta neighbors",
        script="scripts/build_ls_viral_neighbors.py",
    ),
    PipelineStep(
        key="build_ls_viral_neighbor_report",
        description="Build LS-vs-viral nearest-neighbor report tables",
        script="scripts/build_ls_viral_neighbor_report.py",
    ),
    PipelineStep(
        key="build_ls_viral_neighbor_figures",
        description="Plot LS-vs-viral nearest-neighbor report figures",
        script="scripts/build_ls_viral_neighbor_figures.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_neighbors",
        description="Scan recurrent LS clonotypes for exact and near viral neighbors",
        script="scripts/build_ls_recurrent_viral_neighbors.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_neighbor_report",
        description="Compare recurrent viral-neighbor clinical features",
        script="scripts/build_ls_recurrent_viral_neighbor_report.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_stratified_null",
        description="Build the matched recurrent viral-neighbor clinical null",
        script="scripts/build_ls_recurrent_viral_stratified_null.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_beta_groups",
        description="Collapse recurrent viral-neighbor rows to TCR-beta groups",
        script="scripts/build_ls_recurrent_viral_beta_groups.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_target_strata",
        description="Stratify recurrent viral-neighbor beta groups by viral target",
        script="scripts/build_ls_recurrent_viral_target_strata.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_species_sensitivity",
        description="Withhold viral species from the recurrent beta-group null",
        script="scripts/build_ls_recurrent_viral_species_sensitivity.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_target_sensitivity",
        description="Withhold viral targets from the recurrent beta-group null",
        script="scripts/build_ls_recurrent_viral_target_sensitivity.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_epitope_sensitivity",
        description="Withhold LS epitopes from the recurrent beta-group null",
        script="scripts/build_ls_recurrent_viral_epitope_sensitivity.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_sample_burden",
        description="Summarize recurrent viral-neighbor burden by discovery sample",
        script="scripts/build_ls_recurrent_viral_sample_burden.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_sample_sensitivity",
        description="Withhold discovery samples from the recurrent beta-group null",
        script="scripts/build_ls_recurrent_viral_sample_sensitivity.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_vdjdb_sensitivity",
        description="Raise VDJdb confidence cutoffs in the recurrent beta-group null",
        script="scripts/build_ls_recurrent_viral_vdjdb_sensitivity.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_endpoint_readiness",
        description="Summarize clinical endpoint readiness for the recurrent scan",
        script="scripts/build_ls_recurrent_viral_endpoint_readiness.py",
    ),
    PipelineStep(
        key="build_ls_recurrent_viral_robustness_dashboard",
        description="Plot the recurrent viral-neighbor robustness dashboard",
        script="scripts/build_ls_recurrent_viral_robustness_dashboard.py",
    ),
    PipelineStep(
        key="build_ls_viral_negative_controls",
        description="Sample HLA-matched viral negative controls",
        script="scripts/build_ls_viral_negative_controls.py",
    ),
    PipelineStep(
        key="build_ls_viral_benchmark",
        description="Stack positives and controls",
        script="scripts/build_ls_viral_benchmark.py",
    ),
    PipelineStep(
        key="build_benchmark_summary",
        description="Summarize benchmark rows",
        script="scripts/build_benchmark_summary.py",
    ),
    PipelineStep(
        key="build_benchmark_features",
        description="Build numeric benchmark features",
        script="scripts/build_benchmark_features.py",
    ),
    PipelineStep(
        key="build_ls_viral_neighbor_signal",
        description="Compare nearest viral neighbors with HLA-matched controls",
        script="scripts/build_ls_viral_neighbor_signal.py",
    ),
    PipelineStep(
        key="build_ls_viral_candidate_shortlist",
        description="Build the triaged LS-vs-viral candidate shortlist",
        script="scripts/build_ls_viral_candidate_shortlist.py",
    ),
    PipelineStep(
        key="build_ls_viral_clinical_overlap",
        description="Join LS-vs-viral candidates to LS clinical overlap annotations",
        script="scripts/build_ls_viral_clinical_overlap.py",
    ),
    PipelineStep(
        key="build_ls_viral_clinical_report",
        description="Render the LS-vs-viral clinical overlap report",
        script="scripts/build_ls_viral_clinical_report.py",
    ),
    PipelineStep(
        key="build_ls_viral_clinical_figures",
        description="Plot LS-vs-viral clinical overlap tables",
        script="scripts/build_ls_viral_clinical_figures.py",
    ),
    PipelineStep(
        key="build_ls_viral_structure_readiness",
        description="Check LS-vs-viral candidate structure readiness",
        script="scripts/build_ls_viral_structure_readiness.py",
    ),
    PipelineStep(
        key="build_ls_viral_structure_model_plan",
        description="Build planned LS-vs-viral TCR-pMHC model rows",
        script="scripts/build_ls_viral_structure_model_plan.py",
    ),
    PipelineStep(
        key="build_ls_viral_structure_sequence_requirements",
        description="Build missing sequence requirements for planned structures",
        script="scripts/build_ls_viral_structure_sequence_requirements.py",
    ),
    PipelineStep(
        key="build_ls_viral_structure_sequence_targets",
        description="Deduplicate missing structure sequence targets",
        script="scripts/build_ls_viral_structure_sequence_targets.py",
    ),
    PipelineStep(
        key="build_ls_viral_tcr_variable_sequences",
        description="Assemble TCR variable-domain sequence sources",
        script="scripts/build_ls_viral_tcr_variable_sequences.py",
    ),
    PipelineStep(
        key="build_ls_viral_structure_sequence_fill_template",
        description="Build structure sequence curation template",
        script="scripts/build_ls_viral_structure_sequence_fill_template.py",
    ),
    PipelineStep(
        key="build_ls_viral_structure_sequence_target_summary",
        description="Summarize structure sequence fill status",
        script="scripts/build_ls_viral_structure_sequence_target_summary.py",
    ),
    PipelineStep(
        key="build_ls_viral_structure_model_inputs",
        description="Build ready LS-vs-viral TCR-pMHC model inputs",
        script="scripts/build_ls_viral_structure_model_inputs.py",
    ),
    PipelineStep(
        key="build_ls_viral_structure_model_input_report",
        description="Build LS-vs-viral TCR-pMHC model input report tables",
        script="scripts/build_ls_viral_structure_model_input_report.py",
    ),
    PipelineStep(
        key="build_ls_viral_top_ready_models",
        description="Select top ready LS-vs-viral model pairs",
        script="scripts/build_ls_viral_top_ready_models.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_first_batch",
        description="Build Boltz payloads for the first LS-vs-viral structure batch",
        script="scripts/build_ls_viral_boltz_first_batch.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_cross_dock_batch",
        description="Build swapped LS-vs-viral TCR-pMHC Boltz payloads",
        script="scripts/build_ls_viral_boltz_cross_dock_batch.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_decoy_batch",
        description="Build matched wrong-pMHC Boltz decoy payloads",
        script="scripts/build_ls_viral_boltz_decoy_batch.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_decoy_submit_batch",
        description="Prioritize matched wrong-pMHC decoys for the first Boltz null run",
        script="scripts/build_ls_viral_boltz_decoy_submit_batch.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_run_summary",
        description="Summarize downloaded Boltz first-batch runs",
        script="scripts/build_ls_viral_boltz_run_summary.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_cross_dock_run_summary",
        description="Summarize downloaded Boltz cross-dock runs",
        script="scripts/build_ls_viral_boltz_cross_dock_run_summary.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_decoy_run_summary",
        description="Summarize downloaded Boltz wrong-pMHC decoy runs",
        script="scripts/build_ls_viral_boltz_decoy_run_summary.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_pair_overlay",
        description="Compare downloaded LS-vs-viral Boltz structures",
        script="scripts/build_ls_viral_boltz_pair_overlay.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_contacts",
        description="List LS-vs-viral Boltz CDR3-to-peptide contacts",
        script="scripts/build_ls_viral_boltz_contacts.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_native_cross_dock_contacts",
        description="Compare native and cross-docked Boltz contacts",
        script="scripts/build_ls_viral_boltz_native_cross_dock_contacts.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_decoy_null",
        description="Compare observed cross-docks with wrong-pMHC decoys",
        script="scripts/build_ls_viral_boltz_decoy_null.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_decoy_null_report",
        description="Plot and render the Boltz wrong-pMHC decoy null",
        script="scripts/build_ls_viral_boltz_decoy_null_report.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_case_report",
        description="Render the RNF43/YFV Boltz structure report",
        script="scripts/build_ls_viral_boltz_case_report.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_atlas_report",
        description="Render the multi-case Boltz structure atlas",
        script="scripts/build_ls_viral_boltz_atlas_report.py",
    ),
    PipelineStep(
        key="build_ls_viral_structure_clinical_context",
        description="Join Boltz structure metrics to LS clinical context",
        script="scripts/build_ls_viral_structure_clinical_context.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_decoy_clinical_report",
        description="Plot Boltz decoy specificity with LS clinical context",
        script="scripts/build_ls_viral_boltz_decoy_clinical_report.py",
    ),
    PipelineStep(
        key="build_ls_viral_boltz_decoy_clone_clinical_report",
        description="Plot clone-level Boltz decoy specificity with clinical context",
        script="scripts/build_ls_viral_boltz_decoy_clone_clinical_report.py",
    ),
    PipelineStep(
        key="build_ls_viral_unified_boltz_support",
        description="Unify first-batch and Deng-supported LS Boltz decoy evidence",
        script="scripts/build_ls_viral_unified_boltz_support.py",
    ),
    PipelineStep(
        key="build_ls_viral_enfoldx_top_boltz_inputs",
        description="Build enFoldX handoff tables for top Boltz-supported pairs",
        script="scripts/build_ls_viral_enfoldx_top_boltz_inputs.py",
    ),
    PipelineStep(
        key="build_ls_viral_enfoldx_full_length_csv",
        description="Build the final enFoldX CSV from full-length TCRs",
        script="scripts/build_ls_viral_enfoldx_full_length_csv.py",
    ),
    PipelineStep(
        key="build_ls_viral_enfoldx_msa_inputs",
        description="Build enFoldX AlphaFold 3 MSA inputs for top Boltz pairs",
        script="scripts/build_ls_viral_enfoldx_msa_inputs.py",
    ),
    PipelineStep(
        key="build_ls_viral_enfoldx_fold_inputs",
        description="Build enFoldX AlphaFold 3 fold inputs for top Boltz pairs",
        script="scripts/build_ls_viral_enfoldx_fold_inputs.py",
    ),
    PipelineStep(
        key="build_ls_viral_clinical_source_enrichment",
        description="Compare clinical source skew with all recurrent LS TCRs",
        script="scripts/build_ls_viral_clinical_source_enrichment.py",
    ),
    PipelineStep(
        key="build_ls_viral_clinical_signal_dashboard",
        description="Plot the broad-to-structural clinical signal dashboard",
        script="scripts/build_ls_viral_clinical_signal_dashboard.py",
    ),
    PipelineStep(
        key="build_ls_viral_structure_model_input_figures",
        description="Plot LS-vs-viral TCR-pMHC model input readiness",
        script="scripts/build_ls_viral_structure_model_input_figures.py",
    ),
    PipelineStep(
        key="build_ls_viral_tcr_germline_targets",
        description="Deduplicate missing TCR variable domains into V/J genes",
        script="scripts/build_ls_viral_tcr_germline_targets.py",
    ),
    PipelineStep(
        key="build_ls_viral_candidate_report",
        description="Build the compact LS-vs-viral candidate report",
        script="scripts/build_ls_viral_candidate_report.py",
    ),
    PipelineStep(
        key="build_ls_viral_candidate_markdown",
        description="Render the readable LS-vs-viral candidate report",
        script="scripts/build_ls_viral_candidate_markdown.py",
    ),
    PipelineStep(
        key="build_ls_viral_candidate_figures",
        description="Plot the LS-vs-viral candidate shortlist",
        script="scripts/build_ls_viral_candidate_figures.py",
    ),
    PipelineStep(
        key="build_baseline_scores",
        description="Score untrained baselines",
        script="scripts/build_baseline_scores.py",
    ),
    PipelineStep(
        key="build_benchmark_report",
        description="Build compact report tables",
        script="scripts/build_benchmark_report.py",
    ),
    PipelineStep(
        key="build_benchmark_figures",
        description="Plot benchmark report figures",
        script="scripts/build_benchmark_figures.py",
    ),
    PipelineStep(
        key="build_literature_case_scores",
        description="Score curated literature cases",
        script="scripts/build_literature_case_scores.py",
    ),
    PipelineStep(
        key="build_literature_case_figures",
        description="Plot curated literature cases",
        script="scripts/build_literature_case_figures.py",
    ),
)


def select_steps(
    steps: Sequence[PipelineStep] = LOCAL_REBUILD_STEPS,
    start_at: str | None = None,
    stop_after: str | None = None,
) -> tuple[PipelineStep, ...]:
    """Select an inclusive pipeline window."""
    start_index = 0 if start_at is None else _step_index(steps, start_at)
    stop_index = len(steps) if stop_after is None else _step_index(steps, stop_after) + 1

    if start_index >= stop_index:
        raise ValueError(f"start step {start_at!r} comes after stop step {stop_after!r}")

    return tuple(steps[start_index:stop_index])


def run_steps(
    steps: Sequence[PipelineStep],
    cwd: Path,
    python: str = sys.executable,
    runner: Runner = subprocess.run,
) -> None:
    """Run pipeline scripts in order."""
    for index, step in enumerate(steps, start=1):
        print(f"[{index}/{len(steps)}] {step.key}: {step.description}", flush=True)
        runner(
            [python, step.script],
            cwd=cwd,
            check=True,
        )


def _step_index(steps: Sequence[PipelineStep], key: str) -> int:
    for index, step in enumerate(steps):
        if step.key == key:
            return index

    raise ValueError(f"Unknown pipeline step: {key}")
