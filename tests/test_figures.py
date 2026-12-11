from pathlib import Path

import pandas as pd

from tcrmimicry.figures import (
    CANDIDATE_FIGURE_OUTPUTS,
    CLINICAL_FIGURE_OUTPUTS,
    DENG_BETA_ATLAS_COHORT_BURDEN_FIGURE_OUTPUT,
    DENG_BETA_ATLAS_HLA_BETA_GROUP_FIGURE_OUTPUT,
    DENG_BETA_ATLAS_HLA_EPITOPE_SUMMARY_FIGURE_OUTPUT,
    DENG_BETA_ATLAS_SAMPLE_BURDEN_FIGURE_OUTPUT,
    DENG_BETA_DRIVER_STRUCTURE_QUEUE_FIGURE_OUTPUT,
    DENG_BOLTZ_DECISION_FIGURE_OUTPUT,
    DENG_SPECIFICITY_BETA_GROUP_DRIVER_FIGURE_OUTPUT,
    DENG_SPECIFICITY_DIVERSITY_MODEL_FIGURE_OUTPUT,
    DENG_SPECIFICITY_EPITOPE_STATUS_MODEL_FIGURE_OUTPUT,
    DENG_SPECIFICITY_HEATMAP_FIGURE_OUTPUT,
    DENG_SPECIFICITY_PROFILE_CLUSTER_FIGURE_OUTPUT,
    DENG_SPECIFICITY_STATUS_MODEL_FIGURE_OUTPUT,
    DENG_STRUCTURE_PRIORITY_FIGURE_OUTPUT,
    DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_FIGURE_OUTPUT,
    DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_ENRICHMENT_FIGURE_OUTPUT,
    DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_FIGURE_OUTPUT,
    DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_FIGURE_OUTPUT,
    DUZAGAC_ANTIGEN_PAN_T_FIGURE_OUTPUT,
    DUZAGAC_STATE_ENRICHMENT_FIGURE_OUTPUT,
    FIGURE_OUTPUTS,
    HNSCC_TG4050_EXACT_VIRAL_FIGURE_OUTPUT,
    LITERATURE_FIGURE_OUTPUTS,
    MODEL_INPUT_FIGURE_OUTPUTS,
    NEIGHBOR_FIGURE_OUTPUTS,
    PDAC_VACCINE_VIRAL_TRAJECTORY_FIGURE_OUTPUT,
    RCC_VACCINE_VIRAL_BETA_SUMMARY_FIGURE_OUTPUT,
    SOTON_DMMR_CRC_OVERLAP_FIGURE_OUTPUT,
    STRUCTURE_DECOY_CLONE_DECISION_FIGURE_OUTPUT,
    TCRI_ALL_CELL_RAREFIED_PREPOST_FIGURE_OUTPUT,
    TCRI_NSCLC_ANTIGEN_CELL_TYPE_CONTEXT_FIGURE_OUTPUT,
    TCRI_NSCLC_MANA_VIRAL_DISTANCE_FIGURE_OUTPUT,
    TCRI_NSCLC_MANA_VIRAL_DISTANCE_NULL_FIGURE_OUTPUT,
    TCRI_NSCLC_PUBLIC_VIRAL_OVERLAY_FIGURE_OUTPUT,
    build_candidate_figures,
    build_clinical_figures,
    build_literature_case_figures,
    build_model_input_figures,
    build_neighbor_figures,
    build_report_figures,
    plot_clinical_signal_dashboard,
    plot_clinical_source_enrichment,
    plot_deng_beta_atlas_cohort_burden,
    plot_deng_beta_atlas_hla_beta_group_summary,
    plot_deng_beta_atlas_hla_epitope_summary,
    plot_deng_beta_atlas_sample_burden,
    plot_deng_beta_driver_structure_queue,
    plot_deng_boltz_decision_summary,
    plot_deng_specificity_beta_group_drivers,
    plot_deng_specificity_diversity_model,
    plot_deng_specificity_epitope_heatmap,
    plot_deng_specificity_epitope_status_model,
    plot_deng_specificity_profile_clusters,
    plot_deng_specificity_status_model,
    plot_deng_structure_priority_queue,
    plot_duzagac_antigen_beta_group_driver_state_enrichment,
    plot_duzagac_antigen_beta_group_driver_states,
    plot_duzagac_antigen_beta_group_drivers,
    plot_duzagac_antigen_beta_group_well_modes,
    plot_duzagac_antigen_pan_t_enrichment,
    plot_duzagac_state_enrichment,
    plot_hnscc_tg4050_exact_viral_report,
    plot_pdac_vaccine_viral_trajectory,
    plot_rcc_vaccine_viral_beta_summary,
    plot_recurrent_viral_epitope_sensitivity,
    plot_recurrent_viral_feature_enrichment,
    plot_recurrent_viral_robustness_dashboard,
    plot_recurrent_viral_sample_burden,
    plot_recurrent_viral_sample_sensitivity,
    plot_recurrent_viral_species_sensitivity,
    plot_recurrent_viral_stratified_null,
    plot_recurrent_viral_target_sensitivity,
    plot_recurrent_viral_target_summary,
    plot_recurrent_viral_vdjdb_sensitivity,
    plot_soton_dmmr_crc_overlap,
    plot_structure_decoy_clinical_context,
    plot_structure_decoy_clone_clinical_context,
    plot_structure_decoy_clone_decisions,
    plot_tcri_all_cell_public_viral_prepost,
    plot_tcri_all_cell_rarefied_prepost,
    plot_tcri_nsclc_antigen_cell_type_context,
    plot_tcri_nsclc_mana_viral_distance_null,
    plot_tcri_nsclc_mana_viral_distances,
    plot_tcri_nsclc_public_viral_overlay,
    save_candidate_figures,
    save_clinical_figures,
    save_clinical_signal_dashboard_figure,
    save_clinical_source_enrichment_figure,
    save_deng_beta_atlas_cohort_burden_figure,
    save_deng_beta_atlas_hla_beta_group_figure,
    save_deng_beta_atlas_hla_epitope_summary_figure,
    save_deng_beta_atlas_sample_burden_figure,
    save_deng_beta_driver_structure_queue_figure,
    save_deng_boltz_decision_figure,
    save_deng_specificity_beta_group_driver_figure,
    save_deng_specificity_diversity_model_figure,
    save_deng_specificity_epitope_status_model_figure,
    save_deng_specificity_heatmap_figure,
    save_deng_specificity_profile_cluster_figure,
    save_deng_specificity_status_model_figure,
    save_deng_structure_priority_figure,
    save_duzagac_antigen_beta_group_driver_figure,
    save_duzagac_antigen_beta_group_driver_state_enrichment_figure,
    save_duzagac_antigen_beta_group_driver_state_figure,
    save_duzagac_antigen_beta_group_well_mode_figure,
    save_duzagac_antigen_pan_t_figure,
    save_duzagac_state_enrichment_figure,
    save_hnscc_tg4050_exact_viral_report_figure,
    save_literature_case_figures,
    save_model_input_figures,
    save_neighbor_figures,
    save_pdac_vaccine_viral_trajectory_figure,
    save_rcc_vaccine_viral_beta_summary_figure,
    save_recurrent_viral_epitope_sensitivity_figure,
    save_recurrent_viral_feature_enrichment_figure,
    save_recurrent_viral_robustness_dashboard_figure,
    save_recurrent_viral_sample_burden_figure,
    save_recurrent_viral_sample_sensitivity_figure,
    save_recurrent_viral_species_sensitivity_figure,
    save_recurrent_viral_stratified_null_figure,
    save_recurrent_viral_target_sensitivity_figure,
    save_recurrent_viral_target_summary_figure,
    save_recurrent_viral_vdjdb_sensitivity_figure,
    save_report_figures,
    save_soton_dmmr_crc_overlap_figure,
    save_structure_decoy_clinical_figure,
    save_structure_decoy_clone_clinical_figure,
    save_structure_decoy_clone_decision_figure,
    save_tcri_all_cell_public_viral_prepost_figure,
    save_tcri_all_cell_rarefied_prepost_figure,
    save_tcri_nsclc_antigen_cell_type_context_figure,
    save_tcri_nsclc_mana_viral_distance_figure,
    save_tcri_nsclc_mana_viral_distance_null_figure,
    save_tcri_nsclc_public_viral_overlay_figure,
)


def test_build_report_figures_returns_all_figures() -> None:
    figures = build_report_figures(
        positive_clones=_positive_clones(),
        positive_viral_species=_positive_viral_species(),
        baseline_leaderboard=_baseline_leaderboard(),
    )

    assert set(figures) == set(FIGURE_OUTPUTS)
    assert all(len(figure.axes) == 1 for figure in figures.values())
    assert all(figure.axes[0].patches for figure in figures.values())

    _close_figures(figures)


def test_save_report_figures_writes_pngs(tmp_path: Path) -> None:
    figures = build_report_figures(
        positive_clones=_positive_clones(),
        positive_viral_species=_positive_viral_species(),
        baseline_leaderboard=_baseline_leaderboard(),
    )

    paths = save_report_figures(figures, tmp_path, dpi=72)

    assert set(paths) == set(FIGURE_OUTPUTS)
    assert sorted(path.name for path in paths.values()) == sorted(FIGURE_OUTPUTS.values())
    assert all(path.stat().st_size > 1_000 for path in paths.values())

    _close_figures(figures)


def test_build_literature_case_figures_returns_all_figures() -> None:
    figures = build_literature_case_figures(_literature_pair_scores())

    assert set(figures) == set(LITERATURE_FIGURE_OUTPUTS)
    assert all(len(figure.axes) == 1 for figure in figures.values())
    assert all(figure.axes[0].patches for figure in figures.values())

    _close_figures(figures)


def test_save_literature_case_figures_writes_pngs(tmp_path: Path) -> None:
    figures = build_literature_case_figures(_literature_pair_scores())

    paths = save_literature_case_figures(figures, tmp_path, dpi=72)

    assert set(paths) == set(LITERATURE_FIGURE_OUTPUTS)
    assert sorted(path.name for path in paths.values()) == sorted(
        LITERATURE_FIGURE_OUTPUTS.values()
    )
    assert all(path.stat().st_size > 1_000 for path in paths.values())

    _close_figures(figures)


def test_build_neighbor_figures_returns_all_figures() -> None:
    figures = build_neighbor_figures(
        neighbor_clone_summary=_neighbor_clone_summary(),
        neighbor_viral_species_summary=_neighbor_viral_species_summary(),
    )

    assert set(figures) == set(NEIGHBOR_FIGURE_OUTPUTS)
    assert all(len(figure.axes) == 1 for figure in figures.values())
    assert all(figure.axes[0].patches for figure in figures.values())

    _close_figures(figures)


def test_save_neighbor_figures_writes_pngs(tmp_path: Path) -> None:
    figures = build_neighbor_figures(
        neighbor_clone_summary=_neighbor_clone_summary(),
        neighbor_viral_species_summary=_neighbor_viral_species_summary(),
    )

    paths = save_neighbor_figures(figures, tmp_path, dpi=72)

    assert set(paths) == set(NEIGHBOR_FIGURE_OUTPUTS)
    assert sorted(path.name for path in paths.values()) == sorted(NEIGHBOR_FIGURE_OUTPUTS.values())
    assert all(path.stat().st_size > 1_000 for path in paths.values())

    _close_figures(figures)


def test_build_candidate_figures_returns_all_figures() -> None:
    figures = build_candidate_figures(_candidate_shortlist())

    assert set(figures) == set(CANDIDATE_FIGURE_OUTPUTS)
    assert all(len(figure.axes) == 1 for figure in figures.values())
    assert all(figure.axes[0].patches for figure in figures.values())

    _close_figures(figures)


def test_save_candidate_figures_writes_pngs(tmp_path: Path) -> None:
    figures = build_candidate_figures(_candidate_shortlist())

    paths = save_candidate_figures(figures, tmp_path, dpi=72)

    assert set(paths) == set(CANDIDATE_FIGURE_OUTPUTS)
    assert sorted(path.name for path in paths.values()) == sorted(CANDIDATE_FIGURE_OUTPUTS.values())
    assert all(path.stat().st_size > 1_000 for path in paths.values())

    _close_figures(figures)


def test_build_clinical_figures_returns_all_figures() -> None:
    figures = build_clinical_figures(_clinical_clone_summary())

    assert set(figures) == set(CLINICAL_FIGURE_OUTPUTS)
    assert all(len(figure.axes) == 1 for figure in figures.values())
    assert all(figure.axes[0].patches for figure in figures.values())

    _close_figures(figures)


def test_save_clinical_figures_writes_pngs(tmp_path: Path) -> None:
    figures = build_clinical_figures(_clinical_clone_summary())

    paths = save_clinical_figures(figures, tmp_path, dpi=72)

    assert set(paths) == set(CLINICAL_FIGURE_OUTPUTS)
    assert sorted(path.name for path in paths.values()) == sorted(CLINICAL_FIGURE_OUTPUTS.values())
    assert all(path.stat().st_size > 1_000 for path in paths.values())

    _close_figures(figures)


def test_build_model_input_figures_returns_all_figures() -> None:
    figures = build_model_input_figures(_model_input_summary())

    assert set(figures) == set(MODEL_INPUT_FIGURE_OUTPUTS)
    assert all(len(figure.axes) == 1 for figure in figures.values())
    assert all(figure.axes[0].patches for figure in figures.values())

    _close_figures(figures)


def test_save_model_input_figures_writes_pngs(tmp_path: Path) -> None:
    figures = build_model_input_figures(_model_input_summary())

    paths = save_model_input_figures(figures, tmp_path, dpi=72)

    assert set(paths) == set(MODEL_INPUT_FIGURE_OUTPUTS)
    assert sorted(path.name for path in paths.values()) == sorted(
        MODEL_INPUT_FIGURE_OUTPUTS.values()
    )
    assert all(path.stat().st_size > 1_000 for path in paths.values())

    _close_figures(figures)


def test_plot_structure_decoy_clinical_context_writes_png(tmp_path: Path) -> None:
    figure = plot_structure_decoy_clinical_context(_structure_decoy_context())

    out = save_structure_decoy_clinical_figure(
        figure,
        tmp_path / "decoy_clinical.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_structure_decoy_clone_clinical_context_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_structure_decoy_clone_clinical_context(_structure_decoy_clone_context())

    out = save_structure_decoy_clone_clinical_figure(
        figure,
        tmp_path / "decoy_clone_clinical.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_structure_decoy_clone_decisions_writes_png(tmp_path: Path) -> None:
    figure = plot_structure_decoy_clone_decisions(_structure_decoy_clone_decisions())

    axis = figure.axes[0]
    assert axis.patches[0].get_width() == 1
    assert axis.get_xlabel() == "LS clones"

    out = save_structure_decoy_clone_decision_figure(
        figure,
        tmp_path / STRUCTURE_DECOY_CLONE_DECISION_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_clinical_source_enrichment_writes_png(tmp_path: Path) -> None:
    figure = plot_clinical_source_enrichment(_clinical_source_enrichment())

    out = save_clinical_source_enrichment_figure(
        figure,
        tmp_path / "clinical_source_enrichment.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_clinical_signal_dashboard_writes_png(tmp_path: Path) -> None:
    figure = plot_clinical_signal_dashboard(
        row_null=_recurrent_viral_stratified_null(),
        beta_group_null=_recurrent_viral_stratified_null(),
        decoy_clone_context=_structure_decoy_clone_context(),
    )

    out = save_clinical_signal_dashboard_figure(
        figure,
        tmp_path / "clinical_signal_dashboard.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_recurrent_viral_feature_enrichment_writes_png(tmp_path: Path) -> None:
    figure = plot_recurrent_viral_feature_enrichment(_recurrent_viral_feature_enrichment())

    out = save_recurrent_viral_feature_enrichment_figure(
        figure,
        tmp_path / "recurrent_viral_feature_enrichment.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_recurrent_viral_stratified_null_writes_png(tmp_path: Path) -> None:
    figure = plot_recurrent_viral_stratified_null(_recurrent_viral_stratified_null())

    out = save_recurrent_viral_stratified_null_figure(
        figure,
        tmp_path / "recurrent_viral_stratified_null.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_duzagac_state_enrichment_writes_png(tmp_path: Path) -> None:
    figure = plot_duzagac_state_enrichment(
        cell_enrichment=_duzagac_state_enrichment(),
        clonotype_enrichment=_duzagac_clonotype_state_enrichment(),
    )

    out = save_duzagac_state_enrichment_figure(
        figure,
        tmp_path / DUZAGAC_STATE_ENRICHMENT_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_duzagac_antigen_pan_t_enrichment_writes_png(tmp_path: Path) -> None:
    figure = plot_duzagac_antigen_pan_t_enrichment(_duzagac_antigen_pan_t())

    out = save_duzagac_antigen_pan_t_figure(
        figure,
        tmp_path / DUZAGAC_ANTIGEN_PAN_T_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_duzagac_antigen_beta_group_drivers_writes_png(tmp_path: Path) -> None:
    figure = plot_duzagac_antigen_beta_group_drivers(
        _duzagac_antigen_beta_group_drivers(),
        max_groups_per_well=2,
    )

    out = save_duzagac_antigen_beta_group_driver_figure(
        figure,
        tmp_path / DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_duzagac_antigen_beta_group_driver_states_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_duzagac_antigen_beta_group_driver_states(
        _duzagac_antigen_beta_group_driver_states(),
        max_rows=4,
    )

    out = save_duzagac_antigen_beta_group_driver_state_figure(
        figure,
        tmp_path / DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_duzagac_antigen_beta_group_driver_state_enrichment_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_duzagac_antigen_beta_group_driver_state_enrichment(
        _duzagac_antigen_beta_group_driver_state_enrichment(),
        max_rows=4,
    )

    out = save_duzagac_antigen_beta_group_driver_state_enrichment_figure(
        figure,
        tmp_path / DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_ENRICHMENT_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_duzagac_antigen_beta_group_well_modes_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_duzagac_antigen_beta_group_well_modes(
        _duzagac_antigen_beta_group_well_modes()
    )

    out = save_duzagac_antigen_beta_group_well_mode_figure(
        figure,
        tmp_path / DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_rcc_vaccine_viral_beta_summary_writes_png(tmp_path: Path) -> None:
    figure = plot_rcc_vaccine_viral_beta_summary(
        _rcc_vaccine_viral_beta_chain_summary()
    )

    out = save_rcc_vaccine_viral_beta_summary_figure(
        figure,
        tmp_path / RCC_VACCINE_VIRAL_BETA_SUMMARY_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_hnscc_tg4050_exact_viral_report_writes_png(tmp_path: Path) -> None:
    figure = plot_hnscc_tg4050_exact_viral_report(_hnscc_tg4050_exact_viral_report())

    out = save_hnscc_tg4050_exact_viral_report_figure(
        figure,
        tmp_path / HNSCC_TG4050_EXACT_VIRAL_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_pdac_vaccine_viral_trajectory_writes_png(tmp_path: Path) -> None:
    figure = plot_pdac_vaccine_viral_trajectory(_pdac_vaccine_viral_trajectory())

    out = save_pdac_vaccine_viral_trajectory_figure(
        figure,
        tmp_path / PDAC_VACCINE_VIRAL_TRAJECTORY_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_soton_dmmr_crc_overlap_writes_png(tmp_path: Path) -> None:
    figure = plot_soton_dmmr_crc_overlap(_soton_dmmr_crc_overlap())

    out = save_soton_dmmr_crc_overlap_figure(
        figure,
        tmp_path / SOTON_DMMR_CRC_OVERLAP_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000


def test_plot_tcri_nsclc_antigen_cell_type_context_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_tcri_nsclc_antigen_cell_type_context(
        _tcri_nsclc_antigen_cell_type_response_summary(),
    )

    out = save_tcri_nsclc_antigen_cell_type_context_figure(
        figure,
        tmp_path / TCRI_NSCLC_ANTIGEN_CELL_TYPE_CONTEXT_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000

    _close_figures({"tcri_nsclc_antigen_cell_type_context": figure})
    figure.clf()


def test_plot_tcri_nsclc_mana_viral_distances_writes_png(tmp_path: Path) -> None:
    figure = plot_tcri_nsclc_mana_viral_distances(
        distances=_tcri_mana_viral_distances(),
        patient_summary=_tcri_mana_viral_patient_summary(),
    )

    out = save_tcri_nsclc_mana_viral_distance_figure(
        figure,
        tmp_path / TCRI_NSCLC_MANA_VIRAL_DISTANCE_FIGURE_OUTPUT,
        dpi=72,
    )

    assert len(figure.axes) == 2
    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_tcri_nsclc_mana_viral_distance_null_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_tcri_nsclc_mana_viral_distance_null(
        distance_null=_tcri_mana_viral_distance_null(),
        null_summary=_tcri_mana_viral_distance_null_summary(),
    )

    out = save_tcri_nsclc_mana_viral_distance_null_figure(
        figure,
        tmp_path / TCRI_NSCLC_MANA_VIRAL_DISTANCE_NULL_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_tcri_nsclc_public_viral_overlay_writes_png(tmp_path: Path) -> None:
    figure = plot_tcri_nsclc_public_viral_overlay(_tcri_public_viral_overlay())

    axis = figure.axes[0]
    assert axis.containers[0].patches[0].get_height() == 4 / 7
    assert axis.get_ylabel() == "Fraction of Figure 4-mapped cells"
    assert axis.get_xticklabels()[0].get_text() == "R/MANA\nn=7 cells"

    out = save_tcri_nsclc_public_viral_overlay_figure(
        figure,
        tmp_path / TCRI_NSCLC_PUBLIC_VIRAL_OVERLAY_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_tcri_all_cell_public_viral_prepost_writes_png(tmp_path: Path) -> None:
    figure = plot_tcri_all_cell_public_viral_prepost(
        _tcri_all_cell_public_viral_summary()
    )

    assert len(figure.axes) == 2
    assert all(axis.collections for axis in figure.axes)

    out = save_tcri_all_cell_public_viral_prepost_figure(
        figure,
        tmp_path / "tcri_all_cell_prepost.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_tcri_all_cell_rarefied_prepost_writes_png(tmp_path: Path) -> None:
    figure = plot_tcri_all_cell_rarefied_prepost(
        _tcri_all_cell_rarefied_prepost_deltas()
    )

    assert len(figure.axes) == 2
    assert all(axis.collections for axis in figure.axes)
    assert figure.axes[0].get_ylabel() == "Post - pre fraction"

    out = save_tcri_all_cell_rarefied_prepost_figure(
        figure,
        tmp_path / TCRI_ALL_CELL_RAREFIED_PREPOST_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_recurrent_viral_target_summary_writes_png(tmp_path: Path) -> None:
    figure = plot_recurrent_viral_target_summary(_recurrent_viral_target_summary())

    out = save_recurrent_viral_target_summary_figure(
        figure,
        tmp_path / "recurrent_viral_target_summary.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_recurrent_viral_species_sensitivity_writes_png(tmp_path: Path) -> None:
    figure = plot_recurrent_viral_species_sensitivity(_recurrent_viral_species_sensitivity())

    out = save_recurrent_viral_species_sensitivity_figure(
        figure,
        tmp_path / "recurrent_viral_species_sensitivity.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_recurrent_viral_epitope_sensitivity_writes_png(tmp_path: Path) -> None:
    figure = plot_recurrent_viral_epitope_sensitivity(_recurrent_viral_epitope_sensitivity())

    out = save_recurrent_viral_epitope_sensitivity_figure(
        figure,
        tmp_path / "recurrent_viral_epitope_sensitivity.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_recurrent_viral_sample_sensitivity_writes_png(tmp_path: Path) -> None:
    figure = plot_recurrent_viral_sample_sensitivity(_recurrent_viral_sample_sensitivity())

    out = save_recurrent_viral_sample_sensitivity_figure(
        figure,
        tmp_path / "recurrent_viral_sample_sensitivity.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_recurrent_viral_vdjdb_sensitivity_writes_png(tmp_path: Path) -> None:
    figure = plot_recurrent_viral_vdjdb_sensitivity(_recurrent_viral_vdjdb_sensitivity())

    out = save_recurrent_viral_vdjdb_sensitivity_figure(
        figure,
        tmp_path / "recurrent_viral_vdjdb_sensitivity.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_recurrent_viral_target_sensitivity_writes_png(tmp_path: Path) -> None:
    figure = plot_recurrent_viral_target_sensitivity(_recurrent_viral_target_sensitivity())

    out = save_recurrent_viral_target_sensitivity_figure(
        figure,
        tmp_path / "recurrent_viral_target_sensitivity.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_recurrent_viral_sample_burden_writes_png(tmp_path: Path) -> None:
    figure = plot_recurrent_viral_sample_burden(_recurrent_viral_sample_burden())

    out = save_recurrent_viral_sample_burden_figure(
        figure,
        tmp_path / "recurrent_viral_sample_burden.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_beta_atlas_sample_burden_writes_png(tmp_path: Path) -> None:
    figure = plot_deng_beta_atlas_sample_burden(_deng_beta_atlas_sample_burden())

    out = save_deng_beta_atlas_sample_burden_figure(
        figure,
        tmp_path / DENG_BETA_ATLAS_SAMPLE_BURDEN_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_beta_atlas_cohort_burden_writes_png(tmp_path: Path) -> None:
    figure = plot_deng_beta_atlas_cohort_burden(_deng_beta_atlas_sample_cohort_burden())

    out = save_deng_beta_atlas_cohort_burden_figure(
        figure,
        tmp_path / DENG_BETA_ATLAS_COHORT_BURDEN_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_beta_atlas_hla_epitope_summary_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_deng_beta_atlas_hla_epitope_summary(
        _deng_hla_epitope_summary(),
        _deng_hla_cohort_epitope_summary(),
    )

    out = save_deng_beta_atlas_hla_epitope_summary_figure(
        figure,
        tmp_path / DENG_BETA_ATLAS_HLA_EPITOPE_SUMMARY_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_beta_atlas_hla_beta_group_summary_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_deng_beta_atlas_hla_beta_group_summary(
        _deng_hla_beta_group_summary(),
    )

    out = save_deng_beta_atlas_hla_beta_group_figure(
        figure,
        tmp_path / DENG_BETA_ATLAS_HLA_BETA_GROUP_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_specificity_epitope_heatmap_writes_png(tmp_path: Path) -> None:
    figure = plot_deng_specificity_epitope_heatmap(_deng_specificity_epitope_matrix())

    out = save_deng_specificity_heatmap_figure(
        figure,
        tmp_path / DENG_SPECIFICITY_HEATMAP_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_specificity_status_model_writes_png(tmp_path: Path) -> None:
    figure = plot_deng_specificity_status_model(_deng_specificity_status_model())

    out = save_deng_specificity_status_model_figure(
        figure,
        tmp_path / DENG_SPECIFICITY_STATUS_MODEL_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_specificity_diversity_model_writes_png(tmp_path: Path) -> None:
    figure = plot_deng_specificity_diversity_model(
        _deng_specificity_diversity_model()
    )

    out = save_deng_specificity_diversity_model_figure(
        figure,
        tmp_path / DENG_SPECIFICITY_DIVERSITY_MODEL_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_specificity_profile_clusters_writes_png(tmp_path: Path) -> None:
    figure = plot_deng_specificity_profile_clusters(
        _deng_specificity_profile_cluster_summary()
    )

    out = save_deng_specificity_profile_cluster_figure(
        figure,
        tmp_path / DENG_SPECIFICITY_PROFILE_CLUSTER_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_specificity_epitope_status_model_writes_png(tmp_path: Path) -> None:
    figure = plot_deng_specificity_epitope_status_model(
        _deng_specificity_epitope_status_model()
    )

    out = save_deng_specificity_epitope_status_model_figure(
        figure,
        tmp_path / DENG_SPECIFICITY_EPITOPE_STATUS_MODEL_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_specificity_beta_group_drivers_writes_png(tmp_path: Path) -> None:
    figure = plot_deng_specificity_beta_group_drivers(
        _deng_specificity_beta_group_drivers()
    )

    out = save_deng_specificity_beta_group_driver_figure(
        figure,
        tmp_path / DENG_SPECIFICITY_BETA_GROUP_DRIVER_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_structure_priority_queue_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_deng_structure_priority_queue(_deng_structure_priority_queue())

    out = save_deng_structure_priority_figure(
        figure,
        tmp_path / DENG_STRUCTURE_PRIORITY_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_beta_driver_structure_queue_writes_png(tmp_path: Path) -> None:
    figure = plot_deng_beta_driver_structure_queue(_deng_beta_driver_structure_queue())

    out = save_deng_beta_driver_structure_queue_figure(
        figure,
        tmp_path / DENG_BETA_DRIVER_STRUCTURE_QUEUE_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_deng_boltz_decision_summary_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_deng_boltz_decision_summary(_deng_boltz_decision_summary())

    out = save_deng_boltz_decision_figure(
        figure,
        tmp_path / DENG_BOLTZ_DECISION_FIGURE_OUTPUT,
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_recurrent_viral_robustness_dashboard_writes_png(
    tmp_path: Path,
) -> None:
    figure = plot_recurrent_viral_robustness_dashboard(
        row_null=_recurrent_viral_stratified_null(),
        beta_group_null=_recurrent_viral_stratified_null(),
        species_sensitivity=_recurrent_viral_species_sensitivity(),
        epitope_sensitivity=_recurrent_viral_epitope_sensitivity(),
        sample_sensitivity=_recurrent_viral_sample_sensitivity(),
    )

    out = save_recurrent_viral_robustness_dashboard_figure(
        figure,
        tmp_path / "recurrent_viral_robustness_dashboard.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def _close_figures(figures: dict[str, object]) -> None:
    for figure in figures.values():
        figure.clf()


def _positive_clones() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "ls_clone_id": ["ls:clone-a", "ls:clone-b"],
            "ls_epitope": ["RNF43-3", "TGFBR2-4"],
            "ls_hla": ["HLA-A*02:01", "HLA-B*07:02"],
            "positive_count": [2, 1],
            "positive_hla_match_count": [1, 0],
            "control_count": [100, 100],
        }
    )


def _positive_viral_species() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "viral_antigen_species": ["HBV", "YFV"],
            "positive_count": [2, 1],
            "unique_ls_clones": [2, 1],
            "unique_viral_peptides": [1, 1],
            "median_peptide_edit_similarity": [0.09, 0],
        }
    )


def _baseline_leaderboard() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "rank": [1, 2],
            "score_name": [
                "score_peptide_identity",
                "score_peptide_edit_similarity",
            ],
            "average_precision": [0.01, 0.004],
            "roc_auc": [0.52, 0.35],
            "precision_at_positives": [0, 0],
            "positive_median": [0, 0.09],
            "negative_median": [0, 0.11],
        }
    )


def _structure_decoy_context() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "candidate_rank": [1, 2],
            "ls_epitope": ["RNF43-3", "TGFBR2-4"],
            "viral_antigen_species": ["YFV", "EBV"],
            "viral_epitope": ["LLWNGPMAV", "RPPIFIRRL"],
            "boltz_decoy_signal": [
                "all_observed_beat_decoys",
                "some_observed_decoy_ge",
            ],
            "observed_decoy_group_count": [2, 1],
            "observed_beat_all_decoy_count": [2, 0],
            "survivor_blood_count": [3, 1],
            "previvor_blood_count": [1, 0],
            "tumor_adca_count": [1, 0],
            "premalignant_ta_count": [0, 1],
            "mmrd_crc_associated": [True, False],
            "is_public": [False, True],
        }
    )


def _structure_decoy_clone_context() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "ls_clone_id": [
                "duzagac_2026:RNF43-3_C5",
                "duzagac_2026:TGFBR2-4_C2",
                "duzagac_2026:MSH3_C1",
            ],
            "ls_epitope": ["RNF43-3", "TGFBR2-4", "MSH3"],
            "best_candidate_rank": [1, 4, 20],
            "best_viral_antigen_species": ["YFV", "EBV", "CMV"],
            "best_viral_epitope": ["LLWNGPMAV", "RPPIFIRRL", "NLVPMVATV"],
            "boltz_decoy_signal": [
                "all_observed_beat_decoys",
                "decoys_only",
                "not_tested",
            ],
            "best_decoy_candidate_rank": [1, 4, ""],
            "best_decoy_viral_antigen_species": ["YFV", "EBV", ""],
            "best_decoy_viral_epitope": ["LLWNGPMAV", "RPPIFIRRL", ""],
            "decoy_candidate_count": [1, 1, 0],
            "observed_decoy_candidate_count": [1, 0, 0],
            "beat_all_decoy_candidate_count": [1, 0, 0],
            "survivor_blood_count": [0, 2, 0],
            "previvor_blood_count": [0, 0, 3],
            "tumor_adca_count": [0, 0, 0],
            "premalignant_ta_count": [0, 0, 0],
            "has_exact_cdr3b_reuse": [True, False, False],
            "mmrd_crc_associated": [True, False, False],
            "is_public": [False, True, True],
        }
    )


def _structure_decoy_clone_decisions() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "support_rank": [0, 1, 2, 3],
            "support_call": [
                "observed_beats_decoys",
                "observed_contested",
                "decoys_only",
                "not_tested",
            ],
            "ls_clone_id": [
                "duzagac_2026:RNF43-3_C5",
                "duzagac_2026:RNF43-3_C1",
                "duzagac_2026:RNF43-3_C6",
                "duzagac_2026:MSH3_C1",
            ],
        }
    )


def _clinical_source_enrichment() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "group_id": [
                "all_recurrent_clonotypes",
                "exact_viral_cdr3b_reuse",
            ],
            "group_label": [
                "All recurrent LS TCRs",
                "Exact viral CDR3-beta reuse",
            ],
            "blood_count_sum": [100, 7],
            "tissue_count_sum": [10, 1],
            "blood_fraction": [0.91, 0.88],
            "recurrent_background_blood_fraction": [0.91, 0.91],
        }
    )


def _recurrent_viral_feature_enrichment() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "feature_id": ["any_blood", "adca_or_ta", "public"],
            "feature_label": ["Any blood", "Tumor or TA", "Public clonotype"],
            "viral_neighbor_positive": [10, 2, 4],
            "viral_neighbor_total": [20, 20, 20],
            "viral_neighbor_fraction": [0.5, 0.1, 0.2],
            "non_neighbor_positive": [200, 30, 20],
            "non_neighbor_total": [2000, 2000, 2000],
            "non_neighbor_fraction": [0.1, 0.015, 0.01],
            "odds_ratio": [9, 7.3, 24.8],
            "fisher_p": [0.01, 0.02, 0.001],
        }
    )


def _recurrent_viral_stratified_null() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "feature_id": ["any_blood", "adca_or_ta", "dual_reactive"],
            "feature_label": ["Any blood", "Tumor or TA", "Dual-reactive"],
            "observed_positive": [350, 24, 24],
            "viral_neighbor_total": [1192, 1192, 1192],
            "observed_fraction": [0.294, 0.02, 0.02],
            "null_mean_positive": [20.1, 4.0, 3.0],
            "null_median_positive": [20, 4, 3],
            "null_p05_positive": [15, 1, 0],
            "null_p95_positive": [25, 8, 6],
            "null_median_fraction": [0.017, 0.003, 0.003],
            "empirical_p_ge": [0.001, 0.001, 0.001],
            "stratum_count": [30, 30, 30],
            "variable_stratum_count": [10, 10, 10],
            "permutation_count": [1000, 1000, 1000],
        }
    )


def _recurrent_viral_target_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "viral_antigen_species": ["CMV", "YFV", "CMV", "EBV"],
            "viral_epitope": ["NLVPMVATV", "LLWNGPMAV", "NLVPMVATV", "YVLDHLIVV"],
            "ls_epitope": ["RNF43-3", "RNF43-3", "TGFBR2-4", "MSH3"],
            "beta_group_count": [7, 5, 3, 2],
        }
    )


def _recurrent_viral_species_sensitivity() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "withheld_species": ["none", "CMV", "YFV"],
            "retained_species_count": [4, 3, 3],
            "lost_viral_neighbor_beta_groups": [0, 42, 10],
            "beta_group_total": [100, 100, 100],
            "exact_beta_group_total": [12, 8, 11],
            "feature_id": ["any_blood", "any_blood", "any_blood"],
            "feature_label": ["Any blood", "Any blood", "Any blood"],
            "observed_positive": [30, 18, 28],
            "viral_neighbor_total": [60, 40, 55],
            "observed_fraction": [0.5, 0.45, 0.51],
            "null_mean_positive": [20.1, 12.0, 18.0],
            "null_median_positive": [20, 12, 18],
            "null_p05_positive": [15, 8, 12],
            "null_p95_positive": [25, 16, 24],
            "null_median_fraction": [0.33, 0.30, 0.33],
            "empirical_p_ge": [0.001, 0.002, 0.001],
            "stratum_count": [30, 30, 30],
            "variable_stratum_count": [10, 10, 10],
            "permutation_count": [1000, 1000, 1000],
        }
    )


def _recurrent_viral_epitope_sensitivity() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "withheld_epitope": ["none", "RNF43-3", "TGFBR2-4"],
            "retained_epitope_count": [5, 4, 4],
            "lost_viral_neighbor_beta_groups": [0, 688, 140],
            "beta_group_total": [2544, 1099, 1912],
            "exact_beta_group_total": [52, 20, 45],
            "feature_id": ["any_blood", "any_blood", "any_blood"],
            "feature_label": ["Any blood", "Any blood", "Any blood"],
            "observed_positive": [283, 88, 173],
            "viral_neighbor_total": [957, 269, 817],
            "observed_fraction": [0.296, 0.327, 0.212],
            "null_mean_positive": [232.1, 81.2, 120.0],
            "null_median_positive": [233, 81, 120],
            "null_p05_positive": [215, 67, 104],
            "null_p95_positive": [250, 95, 136],
            "null_median_fraction": [0.243, 0.301, 0.147],
            "empirical_p_ge": [0.001, 0.15, 0.001],
            "stratum_count": [30, 24, 29],
            "variable_stratum_count": [10, 8, 9],
            "permutation_count": [1000, 1000, 1000],
        }
    )


def _recurrent_viral_sample_sensitivity() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "withheld_sample_id": ["none", "S1", "S2"],
            "retained_sample_count": [3, 2, 2],
            "lost_viral_neighbor_beta_groups": [0, 120, 48],
            "beta_group_total": [2544, 2120, 2300],
            "exact_beta_group_total": [52, 42, 48],
            "feature_id": ["any_blood", "any_blood", "any_blood"],
            "feature_label": ["Any blood", "Any blood", "Any blood"],
            "observed_positive": [283, 220, 270],
            "viral_neighbor_total": [957, 837, 909],
            "observed_fraction": [0.296, 0.263, 0.297],
            "null_mean_positive": [232.1, 205.0, 221.0],
            "null_median_positive": [233, 205, 221],
            "null_p05_positive": [215, 188, 201],
            "null_p95_positive": [250, 222, 241],
            "null_median_fraction": [0.243, 0.245, 0.243],
            "empirical_p_ge": [0.001, 0.01, 0.001],
            "stratum_count": [30, 30, 30],
            "variable_stratum_count": [10, 10, 10],
            "permutation_count": [1000, 1000, 1000],
        }
    )


def _recurrent_viral_vdjdb_sensitivity() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "min_vdjdb_score": [0, 1, 2],
            "retained_neighbor_count": [1000, 700, 120],
            "lost_viral_neighbor_beta_groups": [0, 80, 600],
            "beta_group_total": [2544, 2544, 2544],
            "exact_beta_group_total": [52, 40, 10],
            "feature_id": ["any_blood", "any_blood", "any_blood"],
            "feature_label": ["Any blood", "Any blood", "Any blood"],
            "observed_positive": [283, 260, 120],
            "viral_neighbor_total": [957, 877, 357],
            "observed_fraction": [0.296, 0.296, 0.336],
            "null_mean_positive": [232.1, 210.0, 90.0],
            "null_median_positive": [233, 210, 90],
            "null_p05_positive": [215, 190, 72],
            "null_p95_positive": [250, 230, 110],
            "null_median_fraction": [0.243, 0.239, 0.252],
            "empirical_p_ge": [0.001, 0.001, 0.02],
            "stratum_count": [30, 30, 24],
            "variable_stratum_count": [10, 10, 7],
            "permutation_count": [1000, 1000, 1000],
        }
    )


def _recurrent_viral_target_sensitivity() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "withheld_viral_target": [
                "none",
                "YFV LLWNGPMAV",
                "CMV NLVPMVATV",
            ],
            "retained_viral_target_count": [299, 298, 298],
            "lost_viral_neighbor_beta_groups": [0, 120, 80],
            "beta_group_total": [2544, 2544, 2544],
            "exact_beta_group_total": [52, 40, 50],
            "feature_id": ["any_blood", "any_blood", "any_blood"],
            "feature_label": ["Any blood", "Any blood", "Any blood"],
            "observed_positive": [283, 240, 260],
            "viral_neighbor_total": [957, 837, 877],
            "observed_fraction": [0.296, 0.287, 0.296],
            "null_mean_positive": [232.1, 202.0, 210.0],
            "null_median_positive": [233, 202, 210],
            "null_p05_positive": [215, 184, 190],
            "null_p95_positive": [250, 222, 230],
            "null_median_fraction": [0.243, 0.241, 0.239],
            "empirical_p_ge": [0.001, 0.002, 0.001],
            "stratum_count": [30, 30, 30],
            "variable_stratum_count": [10, 10, 10],
            "permutation_count": [1000, 1000, 1000],
        }
    )


def _recurrent_viral_sample_burden() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["P5", "S2", "S10"],
            "table_s5_row_total": [1485, 735, 842],
            "beta_group_total": [1198, 626, 635],
            "viral_neighbor_beta_group_total": [577, 213, 142],
            "non_viral_beta_group_total": [621, 413, 493],
            "viral_neighbor_fraction": [0.482, 0.340, 0.224],
            "exact_beta_group_total": [29, 15, 8],
            "unique_ls_epitope_total": [2, 1, 2],
            "unique_viral_species_total": [10, 8, 7],
            "top_ls_epitope": ["RNF43-3", "RNF43-3", "TGFBR2-4"],
            "top_ls_epitope_beta_group_count": [475, 213, 140],
            "top_viral_species": ["CMV", "CMV", "CMV"],
            "top_viral_species_beta_group_count": [253, 84, 107],
            "survivor_blood_beta_group_count": [44, 31, 46],
            "previvor_blood_beta_group_count": [89, 64, 95],
            "tumor_or_ta_beta_group_count": [2, 1, 7],
            "mmrd_crc_beta_group_count": [0, 0, 1],
        }
    )


def _deng_beta_atlas_sample_burden() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["P_ABDL85", "S_ABDL121", "C_ABDL11"],
            "sample_prefix": ["P", "S", "C"],
            "productive_beta_rows": [100000, 120000, 90000],
            "productive_templates": [120000, 125000, 94000],
            "productive_seq_reads": [0, 0, 0],
            "recurrent_ls_beta_rows": [6, 3, 1],
            "recurrent_ls_beta_templates": [8, 3, 1],
            "recurrent_ls_beta_groups": [7, 3, 1],
            "recurrent_ls_epitopes": [3, 2, 1],
            "recurrent_ls_beta_rows_per_million": [60.0, 25.0, 11.1],
            "recurrent_ls_beta_template_fraction": [0.000067, 0.000024, 0.000011],
            "viral_neighbor_ls_beta_rows": [4, 2, 0],
            "viral_neighbor_ls_beta_templates": [6, 2, 0],
            "viral_neighbor_ls_beta_groups": [4, 2, 0],
            "viral_neighbor_ls_epitopes": [2, 1, 0],
            "viral_neighbor_ls_beta_rows_per_million": [40.0, 16.7, 0.0],
            "viral_neighbor_ls_beta_template_fraction": [0.00005, 0.000016, 0.0],
            "exact_viral_reuse_ls_beta_rows": [1, 1, 0],
            "exact_viral_reuse_ls_beta_templates": [2, 1, 0],
            "exact_viral_reuse_ls_beta_groups": [1, 1, 0],
            "exact_viral_reuse_ls_epitopes": [1, 1, 0],
            "exact_viral_reuse_ls_beta_rows_per_million": [10.0, 8.3, 0.0],
            "exact_viral_reuse_ls_beta_template_fraction": [0.000017, 0.000008, 0.0],
            "vdjdb_viral_beta_rows": [90, 100, 80],
            "vdjdb_viral_beta_templates": [110, 125, 86],
            "vdjdb_viral_beta_rows_per_million": [900.0, 833.3, 888.9],
            "vdjdb_viral_beta_template_fraction": [0.000917, 0.001, 0.000915],
        }
    )


def _deng_beta_atlas_sample_cohort_burden() -> pd.DataFrame:
    burden = _deng_beta_atlas_sample_burden()
    burden["input_material"] = ["Blood", "PBMCs", "Blood"]
    burden["cohort_status"] = ["Previvor", "Survivor", "Control"]
    return burden


def _deng_hla_epitope_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "epitope_id": ["RNF43-3", "MSH3"],
            "hla": ["HLA-A*02:01", "HLA-B*07:02"],
            "hla_compatible_match_rows": [12, 4],
            "viral_neighbor_match_rows": [10, 4],
            "exact_viral_reuse_match_rows": [2, 0],
        }
    )


def _deng_hla_cohort_epitope_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "epitope_id": ["RNF43-3", "RNF43-3", "MSH3"],
            "hla": ["HLA-A*02:01", "HLA-A*02:01", "HLA-B*07:02"],
            "cohort_status": ["Control", "Previvor", "Survivor"],
            "input_material": ["PBMCs", "Blood", "PBMCs"],
            "viral_neighbor_match_rows": [3, 7, 4],
        }
    )


def _deng_hla_beta_group_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "beta_group_id": ["group-a", "group-b", "group-c"],
            "epitope_id": ["RNF43-3", "RNF43-3", "TGFBR2-4"],
            "hla": ["HLA-A*02:01", "HLA-A*02:01", "HLA-B*07:02"],
            "cdr3b": ["CASSA", "CASSB", "CASSC"],
            "trbv": ["TRBV5-5", "TRBV5-6", "TRBV7-9"],
            "trbj": ["TRBJ1-6", "TRBJ2-7", "TRBJ2-7"],
            "hla_compatible_match_rows": [12, 4, 8],
            "viral_neighbor_match_rows": [10, 4, 8],
            "exact_viral_reuse_match_rows": [3, 0, 1],
            "sample_count": [7, 4, 3],
            "boltz_succeeded_candidate_count": [1, 0, 0],
        }
    )


def _deng_specificity_epitope_matrix() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["C1", "C1", "P1", "P1", "S1", "S1"],
            "cohort_status": [
                "Control",
                "Control",
                "Previvor",
                "Previvor",
                "Survivor",
                "Survivor",
            ],
            "input_material": ["PBMCs", "PBMCs", "Blood", "Blood", "PBMCs", "PBMCs"],
            "productive_beta_rows": [100000] * 6,
            "productive_templates": [120000] * 6,
            "rarefaction_depth": [8000] * 6,
            "epitope_id": ["RNF43-3", "MSH3", "RNF43-3", "MSH3", "RNF43-3", "MSH3"],
            "hla": [
                "HLA-A*02:01",
                "HLA-B*07:02",
                "HLA-A*02:01",
                "HLA-B*07:02",
                "HLA-A*02:01",
                "HLA-B*07:02",
            ],
            "donor_has_hla": [True, False, True, False, False, True],
            "viral_neighbor_beta_groups": [1, 0, 4, 0, 0, 2],
            "rarefied_viral_neighbor_beta_groups": [0.08, 0.0, 0.32, 0.0, 0.0, 0.16],
        }
    )


def _deng_specificity_status_model() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "endpoint": ["rarefied_viral_neighbor_beta_groups"] * 3,
            "contrast": [
                "Previvor_minus_Control",
                "Survivor_minus_Control",
                "Previvor_minus_Survivor",
            ],
            "observed_material_adjusted_diff": [0.12, 0.08, 0.04],
            "p_value_two_sided": [0.20, 0.28, 0.62],
        }
    )


def _deng_specificity_diversity_model() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "endpoint": [
                "viral_neighbor_signal_sum",
                "viral_neighbor_signal_sum",
                "viral_neighbor_signal_sum",
                "viral_neighbor_profile_effective_beta_groups",
                "viral_neighbor_profile_effective_beta_groups",
                "viral_neighbor_profile_effective_beta_groups",
            ],
            "contrast": [
                "Previvor_minus_Control",
                "Survivor_minus_Control",
                "Previvor_minus_Survivor",
            ]
            * 2,
            "observed_material_adjusted_diff": [0.2, 0.1, 0.1, 1.5, 0.8, 0.7],
            "p_value_two_sided": [0.3, 0.2, 0.8, 0.1, 0.4, 0.5],
        }
    )


def _deng_specificity_profile_cluster_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "profile_cluster": ["C00_no_signal", "C01", "C02"],
            "cluster_label": ["No LS-viral signal", "C01", "C02"],
            "sample_count": [8, 3, 2],
            "positive_sample_count": [0, 3, 2],
            "control_sample_count": [2, 1, 0],
            "previvor_sample_count": [3, 1, 1],
            "survivor_sample_count": [3, 1, 1],
            "blood_sample_count": [3, 1, 1],
            "pbmc_sample_count": [5, 2, 1],
            "top_dominant_epitope_id": ["", "RNF43-3", "TGFBR2-4"],
        }
    )


def _rcc_vaccine_viral_beta_chain_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "study_id": ["rcc_pcv_braun_2025"] * 6,
            "patient_id": ["RCC101", "RCC101", "RCC101", "RCC102", "RCC102", "RCC104"],
            "phenotype": ["CD4", "CD4", "CD8", "CD4", "CD8", "Unresolved"],
            "cdr3b": ["CASSA", "CASSB", "CASSC", "CASSD", "CASSE", "CASSF"],
            "trbv": ["TRBV1"] * 6,
            "trbj": ["TRBJ1-1"] * 6,
            "viral_beta_status": [
                "exact",
                "one_edit",
                "none",
                "one_edit",
                "none",
                "exact",
            ],
            "viral_neighbor_count": [2, 1, 0, 3, 0, 1],
            "exact_cdr3b_neighbor_count": [1, 0, 0, 0, 0, 1],
            "one_edit_neighbor_count": [1, 1, 0, 3, 0, 0],
            "min_cdr3b_edit_distance": [0, 1, "", 1, "", 0],
            "best_cdr3b_edit_similarity": [1, 0.9, 0, 0.92, 0, 1],
            "viral_species_count": [2, 1, 0, 2, 0, 1],
            "viral_species": ["CMV;YFV", "EBV", "", "CMV;EBV", "", "YFV"],
        }
    )


def _hnscc_tg4050_exact_viral_report() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "rank": [1, 2, 3],
            "patient_id": ["TG4050-02", "TG4050-11", "TG4050-02"],
            "top_feature_name": ["02-YV-9", "11-AY-9", "02-CMV"],
            "antigen_code": ["YV-9", "AY-9", "CMV"],
            "feature_class": [
                "vaccine_neoantigen",
                "vaccine_neoantigen",
                "viral_control",
            ],
            "alpha_beta_count": [24, 263, 1283],
            "paired_cell_count": [171, 873, 11809],
            "exact_cdr3b_alpha_beta_count": [4, 24, 77],
            "exact_cdr3b_alpha_beta_fraction": [0.166, 0.091, 0.060],
            "exact_cdr3b_cell_count": [5, 159, 9067],
            "exact_cdr3b_cell_fraction": [0.029, 0.182, 0.768],
            "viral_species_count": [8, 17, 26],
            "viral_species": ["YFV;CMV", "YFV;CMV", "CMV;EBV"],
            "interpretation": [
                "vaccine tag with multiple exact public viral beta-chain reuse events",
                "vaccine tag with multiple exact public viral beta-chain reuse events",
                "viral-control tag with expected exact public viral beta-chain reuse",
            ],
        }
    )


def _pdac_vaccine_viral_trajectory() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "patient_id": ["CTMS1"] * 5,
            "sample_accession": ["GSM1", "GSM1", "GSM1", "GSM2", "GSM2"],
            "timepoint": ["pcv1", "pcv1", "pcv1", "followup4", "followup4"],
            "preexisting_status": [
                "preexisting",
                "preexisting",
                "not_seen_pre",
                "preexisting",
                "not_seen_pre",
            ],
            "viral_beta_status": ["exact", "none", "one_edit", "one_edit", "none"],
            "alpha_beta_count": [3, 17, 80, 4, 96],
            "paired_cell_count": [4, 22, 100, 4, 120],
        }
    )


def _soton_dmmr_crc_overlap() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["CRA-832-19_TCRB_normal", "CRA-515-15_TCRB_tumour"],
            "patient_id": ["CRA-832-19", "CRA-515-15"],
            "sample_type": ["normal", "tumor"],
            "tissue": ["transverse colon", "ascending colon"],
            "beta_group_id": ["RNF43-3:CSAR", "TGFBR2-4:CATS"],
            "epitope_id": ["RNF43-3", "TGFBR2-4"],
            "hla": ["HLA-A*02:01", "HLA-B*07:02"],
            "cdr3b": ["CSARDRVGNTIYF", "CATSDGETQYF"],
            "trbv": ["TRBV20-1", "TRBV24-1"],
            "trbj": ["TRBJ1-3", "TRBJ2-5"],
            "has_viral_neighbor": [True, True],
            "has_exact_viral_cdr3b_reuse": [True, False],
            "best_viral_antigen_species": ["EBV", "CMV"],
            "best_viral_epitope": ["GLCTLVAML", "TPRVTGGGAM"],
            "templates": [6, 4],
            "seq_reads": [6, 4],
            "productive_frequency": [0.0090497737556561, 0.000025337302844112243],
        }
    )


def _tcri_nsclc_antigen_cell_type_response_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "response": ["R", "R", "NR", "NR"],
            "specificity_group": ["MANA", "Viral", "MANA", "Viral"],
            "cell_type": ["TRM1", "Effector2", "TRM1", "Effector2"],
            "patient_count": [2, 3, 2, 1],
            "cell_count": [100, 80, 200, 40],
            "clone_count": [4, 3, 5, 2],
            "mean_cell_fraction": [0.41, 0.32, 0.52, 0.22],
            "mean_clone_normalized_fraction": [0.35, 0.28, 0.44, 0.19],
        }
    )


def _tcri_mana_viral_distances() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "patient_id": ["MD01-004", "MD01-004", "MD043-003"],
            "response": ["NR", "NR", "R"],
            "relapse": ["N", "N", "N"],
            "mana_figure4_row_id": [1, 2, 3],
            "mana_cdr3_beta": ["CASSAAAA", "CASSBBBB", "CASSCCCC"],
            "mana_cell_count": [10, 4, 3],
            "has_viral_comparator": [True, True, True],
            "viral_figure4_row_id": [4, 4, 5],
            "viral_cdr3_beta": ["CASSAAAT", "CASSAAAT", "CASSCCCA"],
            "viral_specificity": ["Viral (Influenza)"] * 3,
            "viral_cell_count": [5, 5, 8],
            "cdr3b_edit_distance": [1, 4, 1],
            "cdr3b_edit_similarity": [0.875, 0.5, 0.875],
        }
    )


def _tcri_mana_viral_patient_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "patient_id": ["MD043-003", "MD01-004"],
            "response": ["R", "NR"],
            "relapse": ["N", "N"],
            "matched_mana_rows": [1, 2],
            "matched_viral_rows": [1, 1],
            "mana_rows_with_viral_comparator": [1, 2],
            "exact_beta_matches": [0, 0],
            "near_beta_matches": [1, 1],
            "min_nearest_cdr3b_edit_distance": [1, 1],
            "median_nearest_cdr3b_edit_distance": [1, 2.5],
            "mean_nearest_cdr3b_edit_distance": [1, 2.5],
            "fraction_mana_nearest_le2": [1, 0.5],
        }
    )


def _tcri_mana_viral_distance_null() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "iteration": [0, 1, 2, 3, 4],
            "sampled_mana_rows": [3, 3, 3, 3, 3],
            "min_nearest_cdr3b_edit_distance": [1, 2, 2, 3, 3],
            "median_nearest_cdr3b_edit_distance": [2, 3, 3, 4, 4],
            "mean_nearest_cdr3b_edit_distance": [2.0, 3.0, 3.2, 4.0, 4.2],
            "fraction_mana_nearest_le2": [0.4, 0.2, 0.0, 0.0, 0.0],
        }
    )


def _tcri_mana_viral_distance_null_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "metric": ["mean_nearest_cdr3b_edit_distance"],
            "observed": [1.8],
            "null_median": [3.2],
            "null_p05": [2.2],
            "null_p95": [4.16],
            "p_null_lte_observed": [0.0],
            "p_null_gte_observed": [1.0],
        }
    )


def _tcri_public_viral_overlay() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "patient_id": [
                "MD01-004",
                "MD01-004",
                "MD01-005",
                "MD043-003",
                "MD043-011",
            ],
            "response": ["R", "R", "R", "NR", "NR"],
            "relapse": ["N", "N", "N", "N", "Y"],
            "figure4_row_id": [1, 2, 3, 4, 5],
            "cdr3_beta": [
                "CASSAAAA",
                "CASSBBBB",
                "CASSCCCC",
                "CASSDDDD",
                "CASSEEEE",
            ],
            "figure4_specificity": [
                "MANA",
                "MANA",
                "Viral (CMV)",
                "MANA",
                "Viral (EBV)",
            ],
            "figure4_specificity_group": [
                "MANA",
                "MANA",
                "Viral",
                "MANA",
                "Viral",
            ],
            "cell_count": [4, 3, 3, 2, 1],
            "public_viral_beta_neighbor_count": [1, 0, 1, 1, 0],
            "nearest_cdr3b_edit_distance": [0, "", 2, 3, ""],
            "best_cdr3b_edit_similarity": [1.0, "", 0.75, 0.625, ""],
            "viral_neighbor_status": ["exact", "none", "near", "near", "none"],
            "best_viral_cdr3b": ["CASSAAAA", "", "CASSCCAA", "CASSDDDA", ""],
            "best_viral_source_record": ["vdjdb:1", "", "vdjdb:2", "vdjdb:3", ""],
            "best_viral_antigen_species": ["CMV", "", "YFV", "EBV", ""],
            "best_viral_epitope": ["NLVPMVATV", "", "LLWNGPMAV", "GLCTLVAML", ""],
            "best_viral_hla": ["HLA-A*02:01", "", "HLA-A*02:01", "", ""],
            "best_viral_hla_annotated": [True, False, True, False, False],
            "best_viral_vdjdb_score": [3, "", 2, 1, ""],
        }
    )


def _tcri_all_cell_public_viral_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "dataset_id": ["yost", "yost", "zhang", "zhang"],
            "patient_id": ["P1", "P1", "P2", "P2"],
            "response": ["R", "R", "NR", "NR"],
            "treatment": ["pre", "post", "pre", "post"],
            "total_beta_chains": [20, 22, 16, 18],
            "total_cells": [100, 110, 80, 90],
            "public_viral_exact_beta_chains": [2, 3, 1, 1],
            "public_viral_exact_cells": [5, 8, 2, 1],
            "public_viral_exact_beta_chain_fraction": [0.1, 0.136, 0.0625, 0.056],
            "public_viral_exact_cell_fraction": [0.05, 0.073, 0.025, 0.011],
            "public_viral_neighbor_beta_chains": [2, 3, 1, 1],
            "public_viral_neighbor_cells": [5, 8, 2, 1],
            "public_viral_neighbor_beta_chain_fraction": [0.1, 0.136, 0.0625, 0.056],
            "public_viral_neighbor_cell_fraction": [0.05, 0.073, 0.025, 0.011],
            "overall_shannon_entropy": [2.0, 2.4, 1.8, 2.1],
            "overall_effective_beta_chains": [7.4, 11.0, 6.0, 8.2],
            "overall_top_cell_fraction": [0.2, 0.18, 0.3, 0.24],
            "public_viral_exact_shannon_entropy": [0.5, 0.9, 0.0, 0.0],
            "public_viral_exact_effective_beta_chains": [1.6, 2.5, 1.0, 1.0],
            "public_viral_exact_top_cell_fraction": [0.8, 0.5, 1.0, 1.0],
        }
    )


def _tcri_all_cell_rarefied_prepost_deltas() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "dataset_id": ["yost", "yost", "yost", "zhang"],
            "patient_id": ["P1", "P2", "P3", "P4"],
            "response": ["R", "R", "NR", "NR"],
            "rarefaction_depth": [100, 100, 100, 100],
            "pre_total_cells": [120, 140, 130, 150],
            "post_total_cells": [130, 150, 160, 170],
            "pre_rarefied_beta_chains": [20.0, 24.0, 32.0, 28.0],
            "post_rarefied_beta_chains": [22.0, 23.0, 26.0, 35.0],
            "delta_rarefied_beta_chains": [2.0, -1.0, -6.0, 7.0],
            "pre_rarefied_public_viral_exact_beta_chains": [2.0, 3.0, 4.0, 1.0],
            "post_rarefied_public_viral_exact_beta_chains": [3.0, 2.0, 2.0, 3.0],
            "delta_rarefied_public_viral_exact_beta_chains": [1.0, -1.0, -2.0, 2.0],
            "pre_rarefied_public_viral_exact_beta_chain_fraction": [
                0.10,
                0.125,
                0.125,
                0.036,
            ],
            "post_rarefied_public_viral_exact_beta_chain_fraction": [
                0.136,
                0.087,
                0.077,
                0.086,
            ],
            "delta_rarefied_public_viral_exact_beta_chain_fraction": [
                0.036,
                -0.038,
                -0.048,
                0.050,
            ],
            "pre_rarefied_public_viral_neighbor_beta_chain_fraction": [
                0.10,
                0.20,
                0.16,
                0.11,
            ],
            "post_rarefied_public_viral_neighbor_beta_chain_fraction": [
                0.14,
                0.25,
                0.18,
                0.13,
            ],
            "delta_rarefied_public_viral_neighbor_beta_chain_fraction": [
                0.04,
                0.05,
                0.02,
                0.02,
            ],
        }
    )


def _deng_specificity_epitope_status_model() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "epitope_id": ["RNF43-3", "RNF43-3", "RNF43-3", "MSH3", "MSH3", "MSH3"],
            "hla": ["HLA-A*02:01", "HLA-A*02:01", "HLA-A*02:01"]
            + ["HLA-B*07:02"] * 3,
            "endpoint": ["rarefied_viral_neighbor_beta_groups"] * 6,
            "contrast": [
                "Previvor_minus_Control",
                "Survivor_minus_Control",
                "Previvor_minus_Survivor",
                "Previvor_minus_Control",
                "Survivor_minus_Control",
                "Previvor_minus_Survivor",
            ],
            "observed_material_adjusted_diff": [0.12, 0.08, 0.04, -0.02, 0.11, -0.13],
            "p_value_two_sided": [0.20, 0.28, 0.62, 0.84, 0.19, 0.35],
        }
    )


def _deng_specificity_beta_group_drivers() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "beta_group_id": ["group-a", "group-a", "group-b", "group-b"],
            "epitope_id": ["RNF43-3", "RNF43-3", "TGFBR2-4", "TGFBR2-4"],
            "cdr3b": ["CASSA", "CASSA", "CASSB", "CASSB"],
            "trbv": ["TRBV5-5", "TRBV5-5", "TRBV7-3", "TRBV7-3"],
            "trbj": ["TRBJ1-6", "TRBJ1-6", "TRBJ2-5", "TRBJ2-5"],
            "contrast": [
                "Previvor_minus_Control",
                "Survivor_minus_Control",
                "Previvor_minus_Control",
                "Survivor_minus_Control",
            ],
            "observed_material_adjusted_diff": [0.12, -0.33, -0.41, 0.07],
            "abs_observed_material_adjusted_diff": [0.12, 0.33, 0.41, 0.07],
        }
    )


def _deng_structure_priority_queue() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "candidate_id": ["candidate-a", "candidate-b", "candidate-c"],
            "priority_tier": [
                "ready_non_cmv",
                "already_modeled",
                "blocked_missing_alpha",
            ],
            "structure_priority_score": [12.5, 8.0, 6.0],
            "epitope_id": ["RNF43-3", "TGFBR2-4", "RNF43-3"],
            "viral_antigen_species": ["YFV", "EBV", "CMV"],
            "viral_epitope": ["LLWNGPMAV", "RPPIFIRRL", "NLVPMVATV"],
            "cdr3b": ["CASSA", "CASSB", "CASSC"],
            "trbv": ["TRBV5-5", "TRBV7-9", "TRBV6-4"],
            "trbj": ["TRBJ1-6", "TRBJ2-7", "TRBJ2-2"],
            "sample_count": [5, 3, 2],
        }
    )


def _deng_beta_driver_structure_queue() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "candidate_id": ["candidate-a", "candidate-b", "candidate-c"],
            "ready_for_new_boltz": [True, False, False],
            "already_boltz_modeled": [False, True, False],
            "epitope_id": ["RNF43-3", "TGFBR2-4", "MSH3"],
            "viral_antigen_species": ["SARS-CoV-2", "CMV", "EBV"],
            "viral_epitope": ["VLQVRDVLV", "NLVPMVATV", "RPPIFIRRL"],
            "cdr3b": ["CASSA", "CASSB", "CASSC"],
            "trbv": ["TRBV5-5", "TRBV7-3", "TRBV6-4"],
            "trbj": ["TRBJ1-6", "TRBJ2-5", "TRBJ2-2"],
            "driver_abs_adjusted_diff": [0.11, 0.08, 0.04],
            "driver_observed_material_adjusted_diff": [0.11, -0.08, 0.04],
        }
    )


def _deng_boltz_decision_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "rank": [1, 2],
            "pair": ["RNF43-3 / SARS-CoV-2", "RNF43-3 / CMV"],
            "interpretation": [
                "clean non-CMV, partial structural mimicry",
                "strong footprint mimicry, public CMV control",
            ],
            "native_ls_vs_viral_cdr3b_pos_j": [0.5, 1.0],
            "ls_tcr_to_viral_cdr3b_pos_j_to_native": [0.4, 0.8],
            "viral_tcr_to_ls_cdr3b_pos_j_to_native": [0.333, 1.0],
        }
    )


def _literature_pair_scores() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "pair_id": [
                "magea3_ttn_a3a",
                "yfv_ns4b_melana_bovay_2018",
            ],
            "epitope_a": ["EVDPIGHLY", "LLWNGPMAV"],
            "hla_a": ["HLA-A*01:01", "HLA-A*02:01"],
            "epitope_b": ["ESDPIVAQY", "ELAGIGILTV"],
            "label": [1, 0],
            "peptide_edit_similarity": [0.56, 0.3],
        }
    )


def _neighbor_clone_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "ls_clone_id": ["ls:clone-a", "ls:clone-b", "ls:clone-c"],
            "ls_epitope": ["RNF43-3", "TGFBR2-4", "BMPR2"],
            "ls_hla": ["HLA-A*02:01", "HLA-B*07:02", "HLA-B*07:02"],
            "neighbor_count": [25, 25, 25],
            "closest_cdr3b_edit_distance": [1, 2, 3],
            "best_cdr3b_edit_similarity": [0.92, 0.86, 0.8],
            "best_peptide_edit_similarity": [0.5, 0.4, 0.3],
            "trbv_match_count": [1, 2, 0],
            "trbj_match_count": [10, 3, 5],
            "unique_viral_species": [3, 4, 2],
            "unique_viral_peptides": [5, 6, 3],
        }
    )


def _neighbor_viral_species_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "viral_antigen_species": ["CMV", "EBV", "InfluenzaA"],
            "neighbor_count": [14, 8, 3],
            "unique_ls_clones": [4, 3, 1],
            "unique_viral_peptides": [3, 2, 1],
            "closest_cdr3b_edit_distance": [1, 2, 2],
            "median_cdr3b_edit_similarity": [0.8, 0.7, 0.6],
            "median_peptide_edit_similarity": [0.1, 0.2, 0.3],
        }
    )


def _candidate_shortlist() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "candidate_id": [
                "candidate:a",
                "candidate:b",
                "candidate:c",
            ],
            "candidate_tier": [
                "exact_vj_reuse",
                "high",
                "deprioritize_public_cmv",
            ],
            "triage_score": [12, 8, 4],
            "ls_clone_id": [
                "duzagac_2026:RNF43-3_C5",
                "duzagac_2026:TGFBR2-4_C1",
                "duzagac_2026:MSH3_C1",
            ],
            "viral_antigen_species": ["YFV", "CMV", "CMV"],
            "viral_epitope": ["LLWNGPMAV", "TPRVTGGGAM", "NLVPMVATV"],
            "best_cdr3b_edit_similarity": [1, 0.93, 0.85],
            "best_peptide_edit_similarity": [0, 0.4, 0],
            "exact_cdr3b_reuse": [True, False, False],
        }
    )


def _model_input_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "target_context": ["ls", "viral", "viral"],
            "model_input_status": ["ready", "ready", "missing_inputs"],
            "model_count": [18, 11, 11],
            "candidate_count": [18, 11, 11],
        }
    )


def _clinical_clone_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "ls_clone_id": [
                "duzagac_2026:RNF43-3_C5",
                "duzagac_2026:TGFBR2-4_C2",
                "duzagac_2026:MSH3_C1",
            ],
            "ls_epitope": ["RNF43-3", "TGFBR2-4", "MSH3"],
            "ls_hla": ["HLA-A*02:01", "HLA-B*07:02", "HLA-A*02:01"],
            "survivor_blood_count": [0, 2, 0],
            "previvor_blood_count": [0, 0, 3],
            "tumor_adca_count": [0, 0, 0],
            "premalignant_ta_count": [0, 0, 0],
            "mmrd_crc_associated": [True, False, False],
            "is_public": [False, True, True],
            "is_dual_reactive": [False, False, False],
            "expansion_category": ["Medium", "Large", "Medium"],
            "has_viral_candidate": [True, True, True],
            "candidate_count": [1, 1, 1],
            "best_candidate_rank": [1, 4, 20],
            "best_triage_score": [12, 7, 4],
            "best_candidate_tier": [
                "exact_vj_reuse",
                "medium",
                "deprioritize_public_cmv",
            ],
            "best_viral_antigen_species": ["YFV", "EBV", "CMV"],
            "best_viral_epitope": ["LLWNGPMAV", "RPPIFIRRL", "NLVPMVATV"],
            "best_cdr3b_edit_distance": [0, 2, 2],
            "best_cdr3b_edit_similarity": [1, 0.89, 0.85],
            "exact_cdr3b_reuse_count": [1, 0, 0],
            "has_exact_cdr3b_reuse": [True, False, False],
            "has_same_trbv": [True, True, True],
            "has_same_trbj": [True, True, True],
            "has_structure_ready_candidate": [True, True, True],
        }
    )


def _duzagac_state_enrichment() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "cell_state": ["Tem", "Tcm", "Tap"],
            "viral_neighbor_state_cells": [2369, 925, 108],
            "other_recurrent_state_cells": [3579, 1919, 279],
            "log2_pseudocount_odds_ratio": [0.45, -0.17, -0.47],
        }
    )


def _duzagac_clonotype_state_enrichment() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "dominant_cell_state": ["Tap", "Tem", "Tcm"],
            "viral_neighbor_state_clonotypes": [31, 248, 383],
            "other_recurrent_state_clonotypes": [7, 169, 262],
            "log2_pseudocount_odds_ratio": [1.4, -0.18, -0.22],
        }
    )


def _duzagac_antigen_pan_t() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "patient_id": ["P1", "S2", "S10"],
            "ls_status": ["Previvor", "Survivor", "Survivor"],
            "epitope_id": ["BMPR2", "RNF43-3", "TGFBR2-4"],
            "antigen_viral_neighbor_cells": [153, 279, 639],
            "pan_t_viral_neighbor_cells": [32, 278, 371],
            "antigen_viral_neighbor_clonotypes": [10, 184, 141],
            "pan_t_viral_neighbor_clonotypes": [3, 138, 50],
            "clonotype_comparison_powered": [True, True, True],
            "log2_viral_neighbor_cell_odds_ratio": [-0.45, 5.84, 0.4],
            "log2_viral_neighbor_clonotype_odds_ratio": [6.77, 6.08, 1.38],
        }
    )


def _duzagac_antigen_beta_group_drivers() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "patient_id": ["P1", "P1", "P5", "P5", "P5"],
            "ls_status": ["Previvor"] * 5,
            "epitope_id": ["BMPR2", "BMPR2", "RNF43-3", "RNF43-3", "RNF43-3"],
            "beta_group_id": ["group-a", "group-b", "group-c", "group-d", "group-e"],
            "cdr3b": ["CASSA", "CASSB", "CASSC", "CASSD", "CASSE"],
            "trbv": ["TRBV5-8", "TRBV6-2", "TRBV7-2", "TRBV25-1", "TRBV4-2"],
            "trbj": ["TRBJ2-7", "TRBJ2-2", "TRBJ2-7", "TRBJ1-5", "TRBJ2-2"],
            "best_viral_antigen_species": ["CMV", "EBV", "CMV", "EBV", "InfluenzaA"],
            "antigen_match_cells": [90, 10, 40, 35, 25],
            "pan_t_match_cells": [0, 2, 0, 1, 0],
            "antigen_match_clonotypes": [1, 1, 4, 3, 2],
            "antigen_unique_alpha_beta_count": [1, 1, 3, 3, 2],
        }
    )


def _duzagac_antigen_beta_group_driver_states() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "patient_id": ["P7", "S10", "P5", "P5"],
            "epitope_id": ["BMPR2", "RNF43-2", "RNF43-3", "RNF43-3"],
            "cdr3b": ["CASSSWT", "CASSSWT", "CASSPRI", "CASSEPG"],
            "antigen_match_cells": [2886, 215, 69, 67],
            "cell_state_counts": [
                "Tem:1442;Tprol:346;Tefex:326;Tcm:158",
                "Tem:95;Tprol:33;Tefex:24;Tcm:17",
                "Tem:31;Tprol:21;Tcm:8;Tnp:4",
                "Tex:33;Tefex:11;Tcm:8;Tem:7",
            ],
        }
    )


def _duzagac_antigen_beta_group_driver_state_enrichment() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "patient_id": ["P7", "S10", "P5", "P5"],
            "epitope_id": ["BMPR2", "RNF43-2", "RNF43-3", "RNF43-3"],
            "cdr3b": ["CASSSWT", "CASSSWT", "CASSPRI", "CASSEPG"],
            "dominant_cell_state": ["Tem", "Tem", "Tem", "Tex"],
            "antigen_match_cells": [2886, 215, 69, 67],
            "driver_state_joined_cells": [2886, 215, 69, 67],
            "background_state_joined_cells": [2030, 484, 702, 704],
            "driver_dominant_state_cells": [1442, 95, 31, 33],
            "background_dominant_state_cells": [290, 78, 127, 66],
            "driver_dominant_state_fraction": [0.50, 0.44, 0.45, 0.49],
            "background_dominant_state_fraction": [0.14, 0.16, 0.18, 0.09],
        }
    )


def _duzagac_antigen_beta_group_well_modes() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "patient_id": ["P7", "S10", "P1", "P5"],
            "epitope_id": ["BMPR2", "RNF43-2", "BMPR2", "RNF43-3"],
            "signal_mode": [
                "clone_dominated",
                "clone_dominated",
                "distributed",
                "distributed",
            ],
            "viral_like_antigen_cells": [2890, 216, 153, 1387],
            "dominant_beta_group_cell_fraction": [0.998, 0.995, 0.484, 0.050],
            "beta_group_effective_count": [1.01, 1.03, 4.13, 180.33],
        }
    )
