from pathlib import Path

import pytest

from tcrmimicry.pipeline import LOCAL_REBUILD_STEPS, PipelineStep, run_steps, select_steps


def test_local_rebuild_steps_are_in_dependency_order() -> None:
    assert [step.key for step in LOCAL_REBUILD_STEPS] == [
        "normalize_ls_supplements",
        "build_viral_tcr_references",
        "build_ls_viral_exact_matches",
        "build_ls_viral_peptide_similarity",
        "build_ls_viral_neighbors",
        "build_ls_viral_neighbor_report",
        "build_ls_viral_neighbor_figures",
        "build_ls_recurrent_viral_neighbors",
        "build_ls_recurrent_viral_neighbor_report",
        "build_ls_recurrent_viral_stratified_null",
        "build_ls_recurrent_viral_beta_groups",
        "build_ls_recurrent_viral_target_strata",
        "build_ls_recurrent_viral_species_sensitivity",
        "build_ls_recurrent_viral_target_sensitivity",
        "build_ls_recurrent_viral_epitope_sensitivity",
        "build_ls_recurrent_viral_sample_burden",
        "build_ls_recurrent_viral_sample_sensitivity",
        "build_ls_recurrent_viral_vdjdb_sensitivity",
        "build_ls_recurrent_viral_endpoint_readiness",
        "build_ls_recurrent_viral_robustness_dashboard",
        "build_ls_viral_negative_controls",
        "build_ls_viral_benchmark",
        "build_benchmark_summary",
        "build_benchmark_features",
        "build_ls_viral_neighbor_signal",
        "build_ls_viral_candidate_shortlist",
        "build_ls_viral_clinical_overlap",
        "build_ls_viral_clinical_report",
        "build_ls_viral_clinical_figures",
        "build_ls_viral_structure_readiness",
        "build_ls_viral_structure_model_plan",
        "build_ls_viral_structure_sequence_requirements",
        "build_ls_viral_structure_sequence_targets",
        "build_ls_viral_tcr_variable_sequences",
        "build_ls_viral_structure_sequence_fill_template",
        "build_ls_viral_structure_sequence_target_summary",
        "build_ls_viral_structure_model_inputs",
        "build_ls_viral_structure_model_input_report",
        "build_ls_viral_top_ready_models",
        "build_ls_viral_boltz_first_batch",
        "build_ls_viral_boltz_cross_dock_batch",
        "build_ls_viral_boltz_decoy_batch",
        "build_ls_viral_boltz_decoy_submit_batch",
        "build_ls_viral_boltz_run_summary",
        "build_ls_viral_boltz_cross_dock_run_summary",
        "build_ls_viral_boltz_decoy_run_summary",
        "build_ls_viral_boltz_pair_overlay",
        "build_ls_viral_boltz_contacts",
        "build_ls_viral_boltz_native_cross_dock_contacts",
        "build_ls_viral_boltz_decoy_null",
        "build_ls_viral_boltz_decoy_null_report",
        "build_ls_viral_boltz_case_report",
        "build_ls_viral_boltz_atlas_report",
        "build_ls_viral_structure_clinical_context",
        "build_ls_viral_boltz_decoy_clinical_report",
        "build_ls_viral_boltz_decoy_clone_clinical_report",
        "build_ls_viral_unified_boltz_support",
        "build_ls_viral_enfoldx_top_boltz_inputs",
        "build_ls_viral_enfoldx_full_length_csv",
        "build_ls_viral_enfoldx_msa_inputs",
        "build_ls_viral_enfoldx_fold_inputs",
        "build_ls_viral_clinical_source_enrichment",
        "build_ls_viral_clinical_signal_dashboard",
        "build_ls_viral_structure_model_input_figures",
        "build_ls_viral_tcr_germline_targets",
        "build_ls_viral_candidate_report",
        "build_ls_viral_candidate_markdown",
        "build_ls_viral_candidate_figures",
        "build_baseline_scores",
        "build_benchmark_report",
        "build_benchmark_figures",
        "build_literature_case_scores",
        "build_literature_case_figures",
    ]


def test_select_steps_returns_inclusive_window() -> None:
    steps = _steps()

    selected = select_steps(
        steps,
        start_at="second",
        stop_after="third",
    )

    assert [step.key for step in selected] == ["second", "third"]


def test_select_steps_rejects_unknown_step() -> None:
    with pytest.raises(ValueError, match="Unknown pipeline step"):
        select_steps(_steps(), start_at="nope")


def test_select_steps_rejects_start_after_stop() -> None:
    with pytest.raises(ValueError, match="comes after stop"):
        select_steps(_steps(), start_at="third", stop_after="second")


def test_run_steps_invokes_runner_in_order(capsys: pytest.CaptureFixture[str]) -> None:
    calls = []

    def runner(command: list[str], **kwargs: object) -> None:
        calls.append((command, kwargs))

    run_steps(
        _steps()[:2],
        cwd=Path("/tmp/project"),
        python="python",
        runner=runner,
    )

    assert calls == [
        (
            ["python", "scripts/first.py"],
            {"cwd": Path("/tmp/project"), "check": True},
        ),
        (
            ["python", "scripts/second.py"],
            {"cwd": Path("/tmp/project"), "check": True},
        ),
    ]
    assert "[1/2] first: First step" in capsys.readouterr().out


def _steps() -> tuple[PipelineStep, ...]:
    return (
        PipelineStep("first", "First step", "scripts/first.py"),
        PipelineStep("second", "Second step", "scripts/second.py"),
        PipelineStep("third", "Third step", "scripts/third.py"),
    )
