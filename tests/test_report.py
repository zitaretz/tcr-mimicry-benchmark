import pandas as pd
import pytest

from tcrmimicry.report import (
    BLOCKED_MODEL_INPUT_COLUMNS,
    CANDIDATE_MISSING_INPUT_COLUMNS,
    CANDIDATE_REPORT_COLUMNS,
    DENG_BOLTZ_DECISION_SUMMARY_COLUMNS,
    MODEL_INPUT_SUMMARY_COLUMNS,
    NEIGHBOR_CLONE_SUMMARY_COLUMNS,
    NEIGHBOR_TOP_COLUMNS,
    NEIGHBOR_VIRAL_SPECIES_SUMMARY_COLUMNS,
    READY_MODEL_INPUT_COLUMNS,
    READY_MODEL_PAIR_COLUMNS,
    REPORT_BASELINE_LEADERBOARD_COLUMNS,
    REPORT_OVERVIEW_COLUMNS,
    REPORT_POSITIVE_CLONE_COLUMNS,
    REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS,
    TOP_READY_MODEL_INPUT_COLUMNS,
    build_baseline_leaderboard,
    build_benchmark_report,
    build_candidate_report,
    build_deng_boltz_decision_summary,
    build_model_input_report,
    build_neighbor_report,
    build_ready_model_pairs,
    build_top_ready_model_report,
    render_boltz_atlas_markdown,
    render_boltz_case_markdown,
    render_boltz_decoy_null_markdown,
    render_candidate_markdown,
    render_clinical_overlap_markdown,
    render_clinical_source_enrichment_markdown,
    render_crc_gse164522_markdown,
    render_deng_boltz_cross_dock_markdown,
    render_duzagac_single_cell_markdown,
    render_recurrent_viral_beta_group_markdown,
    render_recurrent_viral_endpoint_readiness_markdown,
    render_recurrent_viral_epitope_sensitivity_markdown,
    render_recurrent_viral_neighbor_markdown,
    render_recurrent_viral_sample_burden_markdown,
    render_recurrent_viral_sample_sensitivity_markdown,
    render_recurrent_viral_species_sensitivity_markdown,
    render_recurrent_viral_stratified_null_markdown,
    render_recurrent_viral_target_markdown,
    render_recurrent_viral_target_sensitivity_markdown,
    render_recurrent_viral_vdjdb_sensitivity_markdown,
    render_structure_decoy_clinical_markdown,
    render_structure_decoy_clone_clinical_markdown,
    render_structure_decoy_evidence_atlas_markdown,
    select_blocked_model_inputs,
    select_ready_model_inputs,
    select_top_neighbors,
    select_top_ready_model_inputs,
    summarize_missing_modeling_inputs,
    summarize_model_inputs,
    summarize_neighbors_by_clone,
    summarize_neighbors_by_viral_species,
    summarize_overview,
    summarize_positive_clones,
    summarize_positive_viral_species,
)


def test_build_benchmark_report_returns_all_tables() -> None:
    report = build_benchmark_report(
        clone_summary=_clone_summary(),
        viral_species_summary=_viral_species_summary(),
        peptide_quantiles=_peptide_quantiles(),
        baseline_metrics=_baseline_metrics(),
    )

    assert set(report) == {
        "overview",
        "positive_clones",
        "positive_viral_species",
        "baseline_leaderboard",
    }


def test_summarize_overview_builds_one_row_snapshot() -> None:
    overview = summarize_overview(
        clone_summary=_clone_summary(),
        viral_species_summary=_viral_species_summary(),
        peptide_quantiles=_peptide_quantiles(),
        baseline_metrics=_baseline_metrics(),
    )

    row = overview.iloc[0]

    assert list(overview.columns) == list(REPORT_OVERVIEW_COLUMNS)
    assert row["ls_clones"] == 3
    assert row["positive_ls_clones"] == 2
    assert row["positive_examples"] == 3
    assert row["control_examples"] == 300
    assert row["positive_hla_match_count"] == 2
    assert row["control_hla_match_count"] == 300
    assert row["positive_viral_species"] == 2
    assert row["positive_peptide_edit_similarity_median"] == pytest.approx(0.1)
    assert row["control_peptide_edit_similarity_median"] == pytest.approx(0.3)
    assert row["best_baseline_score"] == "score_peptide_identity"
    assert row["best_average_precision"] == 0.6


def test_summarize_positive_clones_filters_and_sorts_hits() -> None:
    positive_clones = summarize_positive_clones(_clone_summary())

    assert list(positive_clones.columns) == list(REPORT_POSITIVE_CLONE_COLUMNS)
    assert positive_clones["ls_clone_id"].tolist() == ["clone-c", "clone-a"]
    assert positive_clones["positive_count"].tolist() == [2, 1]


def test_summarize_positive_viral_species_filters_and_sorts_hits() -> None:
    positive_species = summarize_positive_viral_species(_viral_species_summary())

    assert list(positive_species.columns) == list(
        REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS
    )
    assert positive_species["viral_antigen_species"].tolist() == ["HBV", "YFV"]
    assert positive_species["positive_count"].tolist() == [2, 1]


def test_build_baseline_leaderboard_ranks_peptide_scores_only() -> None:
    leaderboard = build_baseline_leaderboard(_baseline_metrics())

    assert list(leaderboard.columns) == list(REPORT_BASELINE_LEADERBOARD_COLUMNS)
    assert leaderboard["rank"].tolist() == [1, 2]
    assert leaderboard["score_name"].tolist() == [
        "score_peptide_identity",
        "score_peptide_edit_similarity",
    ]


def test_build_neighbor_report_returns_all_tables() -> None:
    report = build_neighbor_report(_neighbors())

    assert set(report) == {
        "top_neighbors",
        "clone_summary",
        "viral_species_summary",
    }


def test_build_candidate_report_merges_shortlist_with_readiness() -> None:
    report = build_candidate_report(
        candidate_shortlist=_candidate_shortlist(),
        structure_readiness=_structure_readiness(),
    )

    assert list(report.columns) == list(CANDIDATE_REPORT_COLUMNS)
    assert report["rank"].tolist() == [1, 2, 3]
    assert report["candidate_id"].tolist() == [
        "candidate:exact",
        "candidate:near",
        "candidate:public-cmv",
    ]
    assert report["chain_context_level"].tolist() == [
        "paired_cdr3_with_vj",
        "beta_cdr3",
        "paired_cdr3",
    ]
    assert report["interpretation"].tolist() == [
        "exact beta reuse with matching TRBV/TRBJ",
        "near beta neighbor with matching TRBJ",
        "deprioritized public CMV NLVPMVATV beta-neighbor",
    ]


def test_build_candidate_report_returns_empty_schema_without_candidates() -> None:
    report = build_candidate_report(
        candidate_shortlist=pd.DataFrame(),
        structure_readiness=pd.DataFrame(),
    )

    assert report.empty
    assert list(report.columns) == list(CANDIDATE_REPORT_COLUMNS)


def test_render_candidate_markdown_summarizes_top_rows() -> None:
    report = build_candidate_report(
        candidate_shortlist=_candidate_shortlist(),
        structure_readiness=_structure_readiness(),
    )

    markdown = render_candidate_markdown(report, max_rows=2)

    assert markdown.startswith("# LS-vs-viral candidate report")
    assert "- Candidate pairs: 3" in markdown
    assert "- Exact CDR3-beta reuse pairs: 1" in markdown
    assert "- Public CMV NLVPMVATV pairs: 1" in markdown
    assert (
        "| 1 | RNF43-3_C5 | YFV LLWNGPMAV | HLA-A\\*02:01 | "
        "edit 1; similarity 0.900 | exact beta reuse with matching TRBV/TRBJ | "
        "paired_cdr3_with_vj; missing full alpha/beta variable-domain sequences |"
        in markdown
    )
    assert "candidate:public-cmv" not in markdown


def test_render_candidate_markdown_returns_empty_message_without_candidates() -> None:
    markdown = render_candidate_markdown(pd.DataFrame())

    assert "No LS-vs-viral candidates" in markdown


def test_render_candidate_markdown_rejects_nonpositive_row_count() -> None:
    with pytest.raises(ValueError, match="max_rows"):
        render_candidate_markdown(_candidate_shortlist(), max_rows=0)


def test_render_boltz_case_markdown_summarizes_native_and_cross_docks() -> None:
    markdown = render_boltz_case_markdown(
        native_cross_dock_geometry=_boltz_geometry(),
        pair_geometry=_boltz_pair_geometry(),
        contact_overlap=_boltz_contact_overlap(),
        cross_dock_summary=_boltz_cross_dock_summary(),
    )

    assert markdown.startswith("# RNF43-3 / YFV Boltz structure report")
    assert "- Completed native contexts: 2" in markdown
    assert "- Completed cross-dock contexts: 2" in markdown
    assert "- Native peptide C-alpha RMSD after HLA/B2M alignment: 0.890 A" in markdown
    assert "- Native CDR3-beta peptide-position Jaccard: 0.200" in markdown
    assert (
        "| RNF43-3 TCR on YFV pMHC | LLWNGPMAV | 0.962 | 0.962 | 16 | 14 | 3;4;5;6 |"
        in markdown
    )
    assert "| RNF43-3 TCR on YFV pMHC | 1.444 A | 0.242 A | 14/8 | 5 | 0.200 |" in markdown
    assert "![Native and cross-docked CDR3-peptide contacts]" in markdown
    assert "do not prove TCR cross-reactivity" in markdown


def test_render_boltz_case_markdown_returns_empty_message_without_geometry() -> None:
    markdown = render_boltz_case_markdown(
        native_cross_dock_geometry=pd.DataFrame(),
        pair_geometry=pd.DataFrame(),
        contact_overlap=pd.DataFrame(),
    )

    assert "No completed native/cross-dock Boltz case is available" in markdown


def test_render_boltz_atlas_markdown_summarizes_multiple_cases() -> None:
    markdown = render_boltz_atlas_markdown(
        native_cross_dock_geometry=_boltz_geometry(),
        pair_geometry=_boltz_pair_geometry(),
        contact_overlap=_boltz_contact_overlap(),
        cross_dock_summary=_boltz_cross_dock_summary(),
    )

    assert markdown.startswith("# LS-vs-viral Boltz structure atlas")
    assert "- Completed candidate pairs: 1" in markdown
    assert "- Completed cross-dock contexts: 2" in markdown
    assert "| 1 | RNF43-3 vs YFV | HLA-A\\*02:01 | 0.890 A | 2.775 A | 5 | 0.200 |" in markdown
    assert "| 1 | RNF43-3 TCR on YFV pMHC | 0.962 | 1.444 A | 0.242 A | 14/8 | 5 | 0.200 |" in markdown


def test_render_boltz_decoy_null_markdown_summarizes_observed_vs_decoys() -> None:
    markdown = render_boltz_decoy_null_markdown(
        pd.DataFrame(
            [
                {
                    "selection_rank": 1,
                    "source_tcr_label": "RNF43-3",
                    "target_pmhc_context": "viral",
                    "ls_epitope": "RNF43-3",
                    "observed_cross_dock_completed": True,
                    "observed_iptm": 0.96,
                    "decoy_iptm_median": 0.91,
                    "decoy_iptm_max": 0.92,
                    "iptm_decoys_ge_observed": 0,
                    "empirical_iptm_p_ge": 0.333333333,
                    "completed_decoy_count": 2,
                },
                {
                    "selection_rank": 2,
                    "source_tcr_label": "RNF43-3",
                    "target_pmhc_context": "viral",
                    "ls_epitope": "RNF43-3",
                    "observed_cross_dock_completed": False,
                    "observed_iptm": "",
                    "decoy_iptm_median": 0.92,
                    "decoy_iptm_max": 0.93,
                    "iptm_decoys_ge_observed": 0,
                    "empirical_iptm_p_ge": "",
                    "completed_decoy_count": 2,
                },
            ]
        )
    )

    assert markdown.startswith("# LS-vs-viral Boltz decoy null")
    assert "- Completed wrong-pMHC decoys: 4" in markdown
    assert "- Source-TCR decoy groups: 2" in markdown
    assert "- Groups with an observed LS/viral cross-dock: 1" in markdown
    assert "- Observed cross-docks beating every matched decoy by ipTM: 1" in markdown
    assert "![Boltz decoy null]" in markdown
    assert "| 1 | RNF43-3 TCR on viral pMHC | 0.960 | 0.910 | 0.920 | 0/2 | 0.333 |" in markdown


def test_render_boltz_decoy_null_markdown_returns_empty_message() -> None:
    markdown = render_boltz_decoy_null_markdown(pd.DataFrame())

    assert "No Boltz decoy-null rows are available yet." in markdown


def test_build_deng_boltz_decision_summary_combines_native_and_cross_docks() -> None:
    decision = build_deng_boltz_decision_summary(
        _deng_boltz_native_overlap(),
        _deng_boltz_cross_dock_summary(),
    )

    assert list(decision.columns) == list(DENG_BOLTZ_DECISION_SUMMARY_COLUMNS)
    assert decision["candidate_id"].tolist() == ["candidate:sars", "candidate:cmv"]
    assert decision["sample_count"].tolist() == [1, 3]

    sars = decision.iloc[0]
    assert sars["pair"] == "RNF43-3 / SARS-CoV-2"
    assert sars["min_crossdock_iptm"] == 0.773
    assert sars["mean_cdr3b_pos_j"] == pytest.approx((0.5 + 0.4 + 0.333) / 3)
    assert sars["min_exact_cdr3b_pair_j"] == 0.091
    assert sars["interpretation"] == "clean non-CMV, partial structural mimicry"


def test_render_deng_boltz_cross_dock_markdown_summarizes_decisions() -> None:
    decision = build_deng_boltz_decision_summary(
        _deng_boltz_native_overlap(),
        _deng_boltz_cross_dock_summary(),
    )

    markdown = render_deng_boltz_cross_dock_markdown(decision)

    assert markdown.startswith("# Deng RNF43 Boltz cross-dock decision summary")
    assert "| RNF43-3 / SARS-CoV-2 | 1 | 0.500 | 0.773 / 0.400 |" in markdown
    assert "clean non-CMV" in markdown
    assert "shifted central-footprint mimicry hypothesis" in markdown


def test_render_structure_decoy_clinical_markdown_summarizes_context() -> None:
    markdown = render_structure_decoy_clinical_markdown(
        pd.DataFrame(
            [
                {
                    "candidate_rank": 1,
                    "ls_epitope": "RNF43-3",
                    "viral_antigen_species": "YFV",
                    "viral_epitope": "LLWNGPMAV",
                    "boltz_decoy_signal": "all_observed_beat_decoys",
                    "observed_decoy_group_count": 2,
                    "observed_beat_all_decoy_count": 2,
                    "completed_decoy_count": 3,
                    "survivor_blood_count": 0,
                    "previvor_blood_count": 1,
                    "tumor_adca_count": 1,
                    "premalignant_ta_count": 0,
                    "mmrd_crc_associated": True,
                    "is_public": False,
                },
                {
                    "candidate_rank": 2,
                    "ls_epitope": "TGFBR2-4",
                    "viral_antigen_species": "EBV",
                    "viral_epitope": "RPPIFIRRL",
                    "boltz_decoy_signal": "decoys_only",
                    "observed_decoy_group_count": 0,
                    "observed_beat_all_decoy_count": 0,
                    "completed_decoy_count": 1,
                    "survivor_blood_count": 1,
                    "previvor_blood_count": 0,
                    "tumor_adca_count": 0,
                    "premalignant_ta_count": 1,
                    "mmrd_crc_associated": False,
                    "is_public": True,
                },
            ]
        )
    )

    assert markdown.startswith("# Boltz decoy specificity with LS clinical context")
    assert "- Candidates with matched wrong-pMHC decoys: 2" in markdown
    assert "- Candidates with observed LS/viral cross-docks: 1" in markdown
    assert "- Candidates whose observed cross-docks all beat decoys: 1" in markdown
    assert "- MMRd CRC-associated candidates in this view: 1" in markdown
    assert "![Boltz decoy clinical context]" in markdown
    assert "| 1 | RNF43-3 / YFV LLWNGPMAV | 2/2 | 3 | S 0; P 1; ADCA 1; TA 0 | yes | no |" in markdown


def test_render_structure_decoy_clinical_markdown_returns_empty_message() -> None:
    markdown = render_structure_decoy_clinical_markdown(pd.DataFrame())

    assert "No Boltz decoy clinical-context rows are available yet." in markdown


def test_render_structure_decoy_clone_clinical_markdown_summarizes_context() -> None:
    markdown = render_structure_decoy_clone_clinical_markdown(
        pd.DataFrame(
            [
                {
                    "ls_clone_id": "duzagac_2026:RNF43-3_C5",
                    "best_decoy_viral_antigen_species": "YFV",
                    "best_decoy_viral_epitope": "LLWNGPMAV",
                    "boltz_decoy_signal": "all_observed_beat_decoys",
                    "candidate_count": 1,
                    "decoy_candidate_count": 1,
                    "observed_decoy_candidate_count": 1,
                    "survivor_blood_count": 0,
                    "previvor_blood_count": 1,
                    "tumor_adca_count": 1,
                    "premalignant_ta_count": 0,
                    "mmrd_crc_associated": True,
                    "is_public": False,
                },
                {
                    "ls_clone_id": "duzagac_2026:MSH3_C1",
                    "best_decoy_viral_antigen_species": "",
                    "best_decoy_viral_epitope": "",
                    "boltz_decoy_signal": "not_tested",
                    "candidate_count": 1,
                    "decoy_candidate_count": 0,
                    "observed_decoy_candidate_count": 0,
                    "survivor_blood_count": 1,
                    "previvor_blood_count": 0,
                    "tumor_adca_count": 0,
                    "premalignant_ta_count": 1,
                    "mmrd_crc_associated": False,
                    "is_public": True,
                },
            ]
        )
    )

    assert markdown.startswith(
        "# Clone-level Boltz decoy specificity with LS clinical context"
    )
    assert "- LS clones in this view: 2" in markdown
    assert "- Clones with Boltz-observed LS/viral cross-docks: 1" in markdown
    assert (
        "- Clones with at least one observed candidate beating every matched decoy: 1"
        in markdown
    )
    assert "- Survivor/previvor blood observations across these clones: 2" in markdown
    assert "- Tumor/TA observations across these clones: 2" in markdown
    assert "![Clone-level Boltz decoy clinical context]" in markdown
    assert (
        "| RNF43-3_C5 | YFV LLWNGPMAV | any observed beats decoys | "
        "S 0; P 1; ADCA 1; TA 0 | 1/1 | yes | no |"
    ) in markdown


def test_render_structure_decoy_clone_clinical_markdown_returns_empty_message() -> None:
    markdown = render_structure_decoy_clone_clinical_markdown(pd.DataFrame())

    assert "No clone-level Boltz decoy clinical rows are available yet." in markdown


def test_render_structure_decoy_evidence_atlas_markdown_summarizes_rows() -> None:
    markdown = render_structure_decoy_evidence_atlas_markdown(
        pd.DataFrame(
            [
                {
                    "candidate_rank": 1,
                    "ls_clone_id": "duzagac_2026:RNF43-3_C5",
                    "ls_epitope": "RNF43-3",
                    "viral_antigen_species": "YFV",
                    "viral_epitope": "LLWNGPMAV",
                    "support_call": "observed_beats_decoys",
                    "observed_direction_count": 2,
                    "supported_direction_count": 2,
                    "completed_decoy_count": 3,
                    "ls_tcr_on_viral_cdr3b_jaccard": 0.2,
                    "viral_tcr_on_ls_cdr3b_jaccard": 0.8,
                    "best_observed_iptm_margin": 0.04,
                    "worst_observed_iptm_margin": 0.01,
                    "survivor_previvor_blood_count": 0,
                    "tumor_ta_count": 0,
                    "mmrd_crc_associated": True,
                },
                {
                    "candidate_rank": 2,
                    "ls_clone_id": "duzagac_2026:RNF43-3_C1",
                    "ls_epitope": "RNF43-3",
                    "viral_antigen_species": "SARS-CoV-2",
                    "viral_epitope": "LLYDANYFL",
                    "support_call": "observed_contested",
                    "observed_direction_count": 2,
                    "supported_direction_count": 0,
                    "completed_decoy_count": 3,
                    "ls_tcr_on_viral_cdr3b_jaccard": 0.75,
                    "viral_tcr_on_ls_cdr3b_jaccard": 0.25,
                    "best_observed_iptm_margin": -0.01,
                    "worst_observed_iptm_margin": -0.05,
                    "survivor_previvor_blood_count": 6,
                    "tumor_ta_count": 1,
                    "mmrd_crc_associated": False,
                },
            ]
        )
    )

    assert markdown.startswith("# LS-vs-viral Boltz evidence atlas")
    assert "- Candidates with matched wrong-pMHC decoys: 2" in markdown
    assert "- Best-supported candidates: 1" in markdown
    assert "- Contested observed candidates: 1" in markdown
    assert "## Best-supported structural mimicry cases" in markdown
    assert "## Contested observed cross-docks" in markdown
    assert "| 1 | RNF43-3 / YFV LLWNGPMAV | RNF43-3_C5 |" in markdown
    assert "| 2 | RNF43-3 / SARS-CoV-2 LLYDANYFL | RNF43-3_C1 |" in markdown


def test_render_structure_decoy_evidence_atlas_markdown_returns_empty_message() -> None:
    markdown = render_structure_decoy_evidence_atlas_markdown(pd.DataFrame())

    assert "No LS-vs-viral Boltz evidence rows are available yet." in markdown


def test_render_clinical_source_enrichment_markdown_summarizes_rows() -> None:
    markdown = render_clinical_source_enrichment_markdown(
        pd.DataFrame(
            [
                {
                    "group_label": "All recurrent LS TCRs",
                    "clone_count": 100,
                    "blood_count_sum": 100,
                    "tissue_count_sum": 10,
                    "blood_fraction": 100 / 110,
                    "odds_ratio_vs_recurrent": 1,
                    "fisher_p_vs_recurrent": 1,
                },
                {
                    "group_label": "Exact viral CDR3-beta reuse",
                    "clone_count": 3,
                    "blood_count_sum": 7,
                    "tissue_count_sum": 1,
                    "blood_fraction": 7 / 8,
                    "odds_ratio_vs_recurrent": 0.7,
                    "fisher_p_vs_recurrent": 0.5,
                },
            ]
        )
    )

    assert markdown.startswith("# LS-vs-viral clinical source enrichment")
    assert "100 blood vs 10 tissue" in markdown
    assert "![Clinical source enrichment]" in markdown
    assert "| Exact viral CDR3-beta reuse | 3 | 7 | 1 | 0.875 | 0.700 | 0.500 |" in markdown


def test_render_clinical_source_enrichment_markdown_returns_empty_message() -> None:
    markdown = render_clinical_source_enrichment_markdown(pd.DataFrame())

    assert "No clinical source-enrichment rows are available yet." in markdown


def test_render_duzagac_single_cell_markdown_summarizes_status_and_state() -> None:
    markdown = render_duzagac_single_cell_markdown(
        antigen_status_summary=pd.DataFrame(
            [
                {
                    "ls_status": "Previvor",
                    "patient_count": 3,
                    "powered_patient_count": 2,
                    "comparison_count": 4,
                    "powered_comparison_count": 3,
                    "powered_hit_comparison_count": 3,
                    "positive_powered_clonotype_comparisons": 3,
                    "positive_powered_cell_comparisons": 2,
                    "median_powered_log2_clonotype_odds_ratio": 8.9,
                    "median_powered_log2_cell_odds_ratio": 6.1,
                }
            ]
        ),
        antigen_enrichment=pd.DataFrame(
            [
                {
                    "patient_id": "P5",
                    "ls_status": "Previvor",
                    "epitope_id": "RNF43-3",
                    "clonotype_comparison_powered": True,
                    "antigen_viral_neighbor_cells": 1,
                    "pan_t_viral_neighbor_cells": 0,
                    "antigen_paired_clonotypes": 680,
                    "pan_t_paired_clonotypes": 3177,
                    "antigen_viral_neighbor_clonotypes": 487,
                    "pan_t_viral_neighbor_clonotypes": 16,
                    "log2_viral_neighbor_clonotype_odds_ratio": 8.915,
                },
                {
                    "patient_id": "S8",
                    "ls_status": "Survivor",
                    "epitope_id": "RNF43-3",
                    "clonotype_comparison_powered": True,
                    "antigen_viral_neighbor_cells": 0,
                    "pan_t_viral_neighbor_cells": 0,
                    "antigen_paired_clonotypes": 443,
                    "pan_t_paired_clonotypes": 2549,
                    "antigen_viral_neighbor_clonotypes": 0,
                    "pan_t_viral_neighbor_clonotypes": 0,
                    "log2_viral_neighbor_clonotype_odds_ratio": 10.0,
                }
            ]
        ),
        clonotype_state_enrichment=pd.DataFrame(
            [
                {
                    "dominant_cell_state": "Tap",
                    "viral_neighbor_state_clonotypes": 31,
                    "other_recurrent_state_clonotypes": 7,
                    "log2_pseudocount_odds_ratio": 1.405,
                    "fisher_exact_p_value": 0.011,
                }
            ]
        ),
    )

    assert markdown.startswith("# Duzagac single-cell LS mimicry report")
    assert "- Powered comparisons with viral-neighbor hits: 3" in markdown
    assert "| Previvor | 3 | 2 | 3/3 | 3/3 | 8.900 | 6.100 |" in markdown
    assert "| P5 | Previvor | RNF43-3 | 680/3177 | 487/16 | 8.915 |" in markdown
    assert "S8" not in markdown
    assert "| Tap | 31 | 7 | 1.405 | 0.011 |" in markdown


def test_render_duzagac_single_cell_markdown_returns_empty_message() -> None:
    markdown = render_duzagac_single_cell_markdown(
        antigen_status_summary=pd.DataFrame(),
        antigen_enrichment=pd.DataFrame(),
        clonotype_state_enrichment=pd.DataFrame(),
    )

    assert "No Duzagac antigen-vs-pan-T status rows are available yet." in markdown


def test_render_crc_gse164522_markdown_summarizes_background_hits() -> None:
    markdown = render_crc_gse164522_markdown(
        sample_summary=pd.DataFrame(
            [
                {
                    "sample_id": "P14_PT",
                    "patient_id": "P14",
                    "tissue": "primary tumor",
                    "cell_count": 20,
                },
                {
                    "sample_id": "P14_PBMC",
                    "patient_id": "P14",
                    "tissue": "PBMC",
                    "cell_count": 30,
                },
            ]
        ),
        overlap=pd.DataFrame(
            [
                {
                    "sample_id": "P14_PT",
                    "patient_id": "P14",
                    "tissue": "primary tumor",
                    "epitope_id": "TGFBR2-4",
                    "cdr3a": "CAVK",
                    "trav": "TRAV12-2",
                    "traj": "TRAJ34",
                    "cdr3b": "CASSPGDEQFF",
                    "trbv": "TRBV25-1",
                    "trbj": "TRBJ2-1",
                    "best_viral_antigen_species": "CMV",
                    "best_viral_epitope": "TPRVTGGGAM",
                    "cell_count": 2,
                }
            ]
        ),
        beta_group_summary=pd.DataFrame(
            [
                {
                    "epitope_id": "TGFBR2-4",
                    "hla": "HLA-B*07:02",
                    "cdr3b": "CASSPGDEQFF",
                    "trbv": "TRBV25-1",
                    "trbj": "TRBJ2-1",
                    "has_viral_neighbor": True,
                    "best_viral_antigen_species": "CMV",
                    "best_viral_epitope": "TPRVTGGGAM",
                    "crc_gse164522_cell_count": 2,
                    "crc_gse164522_sample_count": 1,
                    "crc_gse164522_patient_count": 1,
                    "crc_gse164522_tissues": "primary tumor",
                }
            ]
        ),
    )

    assert markdown.startswith("# GSE164522 CRC background overlap")
    assert "- Patient-by-tissue samples: 2" in markdown
    assert "- Tumour-compartment hit cells: 2" in markdown
    assert (
        "| TGFBR2-4 | HLA-B\\*07:02 | `CASSPGDEQFF / TRBV25-1 / TRBJ2-1` | "
        "CMV TPRVTGGGAM | 2 | 1 | 1 | primary tumor |"
    ) in markdown
    assert (
        "| P14 | primary tumor | TGFBR2-4 | `CAVK / TRAV12-2 / TRAJ34` | "
        "`CASSPGDEQFF / TRBV25-1 / TRBJ2-1` | CMV TPRVTGGGAM | 2 |"
    ) in markdown


def test_render_crc_gse164522_markdown_returns_empty_message() -> None:
    markdown = render_crc_gse164522_markdown(
        sample_summary=pd.DataFrame(),
        overlap=pd.DataFrame(),
        beta_group_summary=pd.DataFrame(),
    )

    assert "No GSE164522 CRC overlap rows are available yet." in markdown


def test_render_recurrent_viral_neighbor_markdown_summarizes_hits() -> None:
    markdown = render_recurrent_viral_neighbor_markdown(
        clinical_summary=pd.DataFrame(
            [
                {
                    "clonotype_id": "S1_RNF43-3_clonotype1",
                    "epitope_id": "RNF43-3",
                    "cdr3b": "CASSIRSSYEQYF",
                    "survivor_blood_count": 1,
                    "previvor_blood_count": 0,
                    "tumor_adca_count": 0,
                    "premalignant_ta_count": 1,
                    "mmrd_crc_overlap_count": 0,
                    "is_public": True,
                    "is_dual_reactive": False,
                    "has_viral_neighbor": True,
                    "has_exact_viral_cdr3b_reuse": True,
                    "nearest_cdr3b_edit_distance": 0,
                    "best_cdr3b_edit_similarity": 1.0,
                    "best_peptide_edit_similarity": 0.1,
                    "best_viral_antigen_species": "YFV",
                    "best_viral_epitope": "LLWNGPMAV",
                },
                {
                    "clonotype_id": "S2_TGFBR2-4_clonotype1",
                    "epitope_id": "TGFBR2-4",
                    "cdr3b": "CASSNOHIT",
                    "survivor_blood_count": 0,
                    "previvor_blood_count": 0,
                    "tumor_adca_count": 0,
                    "premalignant_ta_count": 0,
                    "mmrd_crc_overlap_count": 0,
                    "is_public": False,
                    "is_dual_reactive": False,
                    "has_viral_neighbor": False,
                    "has_exact_viral_cdr3b_reuse": False,
                    "nearest_cdr3b_edit_distance": "",
                    "best_cdr3b_edit_similarity": "",
                    "best_peptide_edit_similarity": "",
                    "best_viral_antigen_species": "",
                    "best_viral_epitope": "",
                },
            ]
        ),
        feature_enrichment=pd.DataFrame(
            [
                {
                    "feature_label": "Any blood",
                    "viral_neighbor_positive": 1,
                    "viral_neighbor_total": 1,
                    "viral_neighbor_fraction": 1.0,
                    "non_neighbor_positive": 0,
                    "non_neighbor_total": 1,
                    "non_neighbor_fraction": 0.0,
                    "odds_ratio": float("inf"),
                    "fisher_p": 1.0,
                }
            ]
        ),
    )

    assert markdown.startswith("# Broad recurrent LS viral-neighbor scan")
    assert "Rows with exact viral CDR3-beta reuse: 1" in markdown
    assert "![Broad recurrent viral-neighbor feature enrichment]" in markdown
    assert "| Any blood | 1/1 | 0/1 | 1.000 | 0.000 | inf | 1.000 |" in markdown
    assert "| RNF43-3 | `CASSIRSSYEQYF` | YFV LLWNGPMAV | 0 | 0.100 |" in markdown


def test_render_recurrent_viral_neighbor_markdown_returns_empty_message() -> None:
    markdown = render_recurrent_viral_neighbor_markdown(
        pd.DataFrame(),
        pd.DataFrame(),
    )

    assert "No recurrent LS viral-neighbor rows are available yet." in markdown


def test_render_recurrent_viral_stratified_null_markdown_summarizes_rows() -> None:
    markdown = render_recurrent_viral_stratified_null_markdown(
        pd.DataFrame(
            [
                {
                    "feature_label": "Any blood",
                    "observed_positive": 35,
                    "viral_neighbor_total": 100,
                    "observed_fraction": 0.35,
                    "null_median_positive": 10,
                    "null_p05_positive": 5,
                    "null_p95_positive": 15,
                    "null_median_fraction": 0.1,
                    "empirical_p_ge": 0.001,
                    "stratum_count": 12,
                    "variable_stratum_count": 6,
                    "permutation_count": 1000,
                }
            ]
        )
    )

    assert markdown.startswith("# Broad recurrent viral-neighbor stratified null")
    assert "Viral-neighbor rows held fixed: 100" in markdown
    assert "12 HLA x CDR3-beta-length x publicness bins" in markdown
    assert "![Broad recurrent viral-neighbor stratified null]" in markdown
    assert "| Any blood | 35/100 | 0.350 | 0.100 | 0.050-0.150 | 0.001 |" in markdown


def test_render_recurrent_viral_stratified_null_markdown_returns_empty_message() -> None:
    markdown = render_recurrent_viral_stratified_null_markdown(pd.DataFrame())

    assert "No recurrent viral-neighbor stratified-null rows are available yet." in markdown


def test_render_recurrent_viral_beta_group_markdown_summarizes_groups() -> None:
    markdown = render_recurrent_viral_beta_group_markdown(
        beta_groups=pd.DataFrame(
            [
                {
                    "epitope_id": "RNF43-3",
                    "hla": "HLA-A*02:01",
                    "cdr3b": "CASSIRSSYEQYF",
                    "trbv": "TRBV19",
                    "trbj": "TRBJ2-7",
                    "representative_cdr3a": "CAVONE",
                    "recurrent_row_count": 3,
                    "sample_count": 2,
                    "unique_cdr3a_count": 2,
                    "survivor_blood_count": 1,
                    "previvor_blood_count": 0,
                    "tumor_adca_count": 0,
                    "premalignant_ta_count": 1,
                    "mmrd_crc_overlap_count": 0,
                    "is_public": True,
                    "is_dual_reactive": False,
                    "has_viral_neighbor": True,
                    "has_exact_viral_cdr3b_reuse": True,
                    "nearest_cdr3b_edit_distance": 0,
                    "best_cdr3b_edit_similarity": 1.0,
                    "best_peptide_edit_similarity": 0.1,
                    "best_viral_antigen_species": "YFV",
                    "best_viral_epitope": "LLWNGPMAV",
                }
            ]
        ),
        feature_enrichment=pd.DataFrame(
            [
                {
                    "feature_label": "Any blood",
                    "viral_neighbor_positive": 1,
                    "viral_neighbor_total": 1,
                    "viral_neighbor_fraction": 1.0,
                    "non_neighbor_positive": 0,
                    "non_neighbor_total": 1,
                    "non_neighbor_fraction": 0.0,
                    "odds_ratio": float("inf"),
                    "fisher_p": 1.0,
                }
            ]
        ),
        stratified_null=pd.DataFrame(
            [
                {
                    "feature_label": "Any blood",
                    "observed_positive": 1,
                    "viral_neighbor_total": 1,
                    "observed_fraction": 1.0,
                    "null_median_positive": 0,
                    "null_p05_positive": 0,
                    "null_p95_positive": 1,
                    "null_median_fraction": 0.0,
                    "empirical_p_ge": 0.5,
                }
            ]
        ),
    )

    assert markdown.startswith("# Broad recurrent LS viral-neighbor beta groups")
    assert "Recurrent LS rows collapsed: 3" in markdown
    assert "Beta groups with exact viral CDR3-beta reuse: 1" in markdown
    assert "| Any blood | 1/1 | 0/1 | 1.000 | 0.000 | inf | 1.000 |" in markdown
    assert "| Any blood | 1/1 | 1.000 | 0.000 | 0.000-1.000 | 0.500 |" in markdown
    assert "| RNF43-3 | `CASSIRSSYEQYF` | TRBV19/TRBJ2-7 | 3/2/2 |" in markdown


def test_render_recurrent_viral_beta_group_markdown_returns_empty_message() -> None:
    markdown = render_recurrent_viral_beta_group_markdown(
        pd.DataFrame(),
        pd.DataFrame(),
        pd.DataFrame(),
    )

    assert "No recurrent viral-neighbor beta-group rows are available yet." in markdown


def test_render_recurrent_viral_target_markdown_summarizes_targets() -> None:
    markdown = render_recurrent_viral_target_markdown(
        pd.DataFrame(
            [
                {
                    "viral_antigen_species": "YFV",
                    "viral_epitope": "LLWNGPMAV",
                    "ls_epitope": "RNF43-3",
                    "beta_group_count": 3,
                    "exact_beta_group_count": 1,
                    "blood_beta_group_count": 2,
                    "public_beta_group_count": 1,
                }
            ]
        )
    )

    assert markdown.startswith("# Recurrent LS viral target strata")
    assert "Best-neighbor beta groups counted: 3" in markdown
    assert "![Recurrent viral-target summary]" in markdown
    assert "| YFV LLWNGPMAV | 3 | 1 | 2 | 1 |" in markdown


def test_render_recurrent_viral_target_markdown_returns_empty_message() -> None:
    markdown = render_recurrent_viral_target_markdown(pd.DataFrame())

    assert "No recurrent LS viral-target rows are available yet." in markdown


def test_render_recurrent_viral_species_sensitivity_markdown_summarizes_rows() -> None:
    markdown = render_recurrent_viral_species_sensitivity_markdown(
        pd.DataFrame(
            [
                {
                    "withheld_species": "none",
                    "lost_viral_neighbor_beta_groups": 0,
                    "beta_group_total": 2,
                    "feature_id": "any_blood",
                    "feature_label": "Any blood",
                    "observed_positive": 1,
                    "viral_neighbor_total": 2,
                    "observed_fraction": 0.5,
                    "null_median_positive": 0,
                    "null_p05_positive": 0,
                    "null_p95_positive": 1,
                    "null_median_fraction": 0.0,
                    "empirical_p_ge": 0.1,
                },
                {
                    "withheld_species": "CMV",
                    "lost_viral_neighbor_beta_groups": 1,
                    "beta_group_total": 2,
                    "feature_id": "any_blood",
                    "feature_label": "Any blood",
                    "observed_positive": 1,
                    "viral_neighbor_total": 1,
                    "observed_fraction": 1.0,
                    "null_median_positive": 0,
                    "null_p05_positive": 0,
                    "null_p95_positive": 1,
                    "null_median_fraction": 0.0,
                    "empirical_p_ge": 0.2,
                },
            ]
        )
    )

    assert markdown.startswith("# Recurrent LS viral-species sensitivity")
    assert "Baseline exact/near viral-neighbor beta groups: 2" in markdown
    assert "![Recurrent viral-species sensitivity]" in markdown
    assert "| CMV | 1 | 1 | 1/1 | 0.000 | 0.200 |" in markdown


def test_render_recurrent_viral_species_sensitivity_markdown_returns_empty() -> None:
    markdown = render_recurrent_viral_species_sensitivity_markdown(pd.DataFrame())

    assert "No recurrent LS viral-species sensitivity rows are available yet." in markdown


def test_render_recurrent_viral_epitope_sensitivity_markdown_summarizes_rows() -> None:
    markdown = render_recurrent_viral_epitope_sensitivity_markdown(
        pd.DataFrame(
            [
                {
                    "withheld_epitope": "none",
                    "lost_viral_neighbor_beta_groups": 0,
                    "beta_group_total": 2,
                    "feature_id": "any_blood",
                    "feature_label": "Any blood",
                    "observed_positive": 1,
                    "viral_neighbor_total": 2,
                    "observed_fraction": 0.5,
                    "null_median_positive": 0,
                    "null_p05_positive": 0,
                    "null_p95_positive": 1,
                    "null_median_fraction": 0.0,
                    "empirical_p_ge": 0.1,
                },
                {
                    "withheld_epitope": "RNF43-3",
                    "lost_viral_neighbor_beta_groups": 1,
                    "beta_group_total": 1,
                    "feature_id": "any_blood",
                    "feature_label": "Any blood",
                    "observed_positive": 1,
                    "viral_neighbor_total": 1,
                    "observed_fraction": 1.0,
                    "null_median_positive": 0,
                    "null_p05_positive": 0,
                    "null_p95_positive": 1,
                    "null_median_fraction": 0.0,
                    "empirical_p_ge": 0.2,
                },
            ]
        )
    )

    assert markdown.startswith("# Recurrent LS epitope sensitivity")
    assert "Baseline exact/near viral-neighbor beta groups: 2" in markdown
    assert "![Recurrent viral-epitope sensitivity]" in markdown
    assert "| RNF43-3 | 1 | 1 | 1/1 | 0.000 | 0.200 |" in markdown


def test_render_recurrent_viral_epitope_sensitivity_markdown_returns_empty() -> None:
    markdown = render_recurrent_viral_epitope_sensitivity_markdown(pd.DataFrame())

    assert "No recurrent LS epitope-sensitivity rows are available yet." in markdown


def test_render_recurrent_viral_sample_sensitivity_markdown_summarizes_rows() -> None:
    markdown = render_recurrent_viral_sample_sensitivity_markdown(
        pd.DataFrame(
            [
                {
                    "withheld_sample_id": "none",
                    "retained_sample_count": 3,
                    "lost_viral_neighbor_beta_groups": 0,
                    "beta_group_total": 2,
                    "feature_id": "any_blood",
                    "feature_label": "Any blood",
                    "observed_positive": 1,
                    "viral_neighbor_total": 2,
                    "observed_fraction": 0.5,
                    "null_median_positive": 0,
                    "null_p05_positive": 0,
                    "null_p95_positive": 1,
                    "null_median_fraction": 0.0,
                    "empirical_p_ge": 0.1,
                },
                {
                    "withheld_sample_id": "S1",
                    "retained_sample_count": 2,
                    "lost_viral_neighbor_beta_groups": 1,
                    "beta_group_total": 1,
                    "feature_id": "any_blood",
                    "feature_label": "Any blood",
                    "observed_positive": 1,
                    "viral_neighbor_total": 1,
                    "observed_fraction": 1.0,
                    "null_median_positive": 0,
                    "null_p05_positive": 0,
                    "null_p95_positive": 1,
                    "null_median_fraction": 0.0,
                    "empirical_p_ge": 0.2,
                },
            ]
        ),
        pd.DataFrame(
            [
                {
                    "table_level": "beta_groups",
                    "feature_id": "any_blood",
                    "feature_label": "Any blood",
                    "entry_total": 2,
                    "feature_positive_total": 1,
                    "viral_neighbor_total": 2,
                    "viral_neighbor_positive": 1,
                    "support_status": "low_support",
                }
            ]
        ),
    )

    assert markdown.startswith("# Recurrent LS sample sensitivity")
    assert "Baseline exact/near viral-neighbor beta groups: 2" in markdown
    assert "![Recurrent viral-sample sensitivity]" in markdown
    assert "| S1 | 1 | 1 | 1/1 | 0.000 | 0.200 |" in markdown
    assert "| beta_groups | Any blood | 1/2 | 1/2 | low_support |" in markdown


def test_render_recurrent_viral_sample_sensitivity_markdown_returns_empty() -> None:
    markdown = render_recurrent_viral_sample_sensitivity_markdown(
        pd.DataFrame(),
        pd.DataFrame(),
    )

    assert "No recurrent LS sample-sensitivity rows are available yet." in markdown


def test_render_recurrent_viral_vdjdb_sensitivity_markdown_summarizes_rows() -> None:
    markdown = render_recurrent_viral_vdjdb_sensitivity_markdown(
        pd.DataFrame(
            [
                {
                    "min_vdjdb_score": 0,
                    "retained_neighbor_count": 10,
                    "lost_viral_neighbor_beta_groups": 0,
                    "beta_group_total": 2,
                    "feature_id": "any_blood",
                    "feature_label": "Any blood",
                    "observed_positive": 1,
                    "viral_neighbor_total": 2,
                    "null_median_fraction": 0.25,
                    "empirical_p_ge": 0.2,
                }
            ]
        )
    )

    assert markdown.startswith("# Recurrent LS VDJdb confidence sensitivity")
    assert "Baseline exact/near viral-neighbor beta groups: 2" in markdown
    assert "![Recurrent viral VDJdb sensitivity]" in markdown
    assert "| 0 | 10 | 2 | 0 | 1/2 | 0.250 | 0.200 |" in markdown


def test_render_recurrent_viral_vdjdb_sensitivity_markdown_returns_empty() -> None:
    markdown = render_recurrent_viral_vdjdb_sensitivity_markdown(pd.DataFrame())

    assert "No recurrent LS VDJdb-sensitivity rows are available yet." in markdown


def test_render_recurrent_viral_target_sensitivity_markdown_summarizes_rows() -> None:
    markdown = render_recurrent_viral_target_sensitivity_markdown(
        pd.DataFrame(
            [
                {
                    "withheld_viral_target": "none",
                    "retained_viral_target_count": 10,
                    "lost_viral_neighbor_beta_groups": 0,
                    "beta_group_total": 2,
                    "feature_id": "any_blood",
                    "feature_label": "Any blood",
                    "observed_positive": 1,
                    "viral_neighbor_total": 2,
                    "observed_fraction": 0.5,
                    "null_median_positive": 0,
                    "null_p05_positive": 0,
                    "null_p95_positive": 1,
                    "null_median_fraction": 0.0,
                    "empirical_p_ge": 0.1,
                },
                {
                    "withheld_viral_target": "YFV LLWNGPMAV",
                    "retained_viral_target_count": 9,
                    "lost_viral_neighbor_beta_groups": 1,
                    "beta_group_total": 2,
                    "feature_id": "any_blood",
                    "feature_label": "Any blood",
                    "observed_positive": 1,
                    "viral_neighbor_total": 1,
                    "observed_fraction": 1.0,
                    "null_median_positive": 0,
                    "null_p05_positive": 0,
                    "null_p95_positive": 1,
                    "null_median_fraction": 0.0,
                    "empirical_p_ge": 0.2,
                },
            ]
        )
    )

    assert markdown.startswith("# Recurrent LS viral-target sensitivity")
    assert "Baseline exact/near viral-neighbor beta groups: 2" in markdown
    assert "![Recurrent viral-target sensitivity]" in markdown
    assert "| YFV LLWNGPMAV | 9 | 1 | 1 | 1/1 | 0.000 | 0.200 |" in markdown


def test_render_recurrent_viral_target_sensitivity_markdown_returns_empty() -> None:
    markdown = render_recurrent_viral_target_sensitivity_markdown(pd.DataFrame())

    assert "No recurrent LS viral-target sensitivity rows are available yet." in markdown


def test_render_recurrent_viral_sample_burden_markdown_summarizes_rows() -> None:
    markdown = render_recurrent_viral_sample_burden_markdown(
        pd.DataFrame(
            [
                {
                    "sample_id": "P5",
                    "beta_group_total": 3,
                    "viral_neighbor_beta_group_total": 2,
                    "exact_beta_group_total": 1,
                    "top_ls_epitope": "RNF43-3",
                    "top_viral_species": "CMV",
                }
            ]
        )
    )

    assert markdown.startswith("# Recurrent LS sample burden")
    assert "Discovery samples: 1" in markdown
    assert "![Recurrent viral sample burden]" in markdown
    assert "| P5 | 3 | 2 | 1 | RNF43-3 | CMV |" in markdown
    assert "not longitudinal clinical-outcome records" in markdown


def test_render_recurrent_viral_sample_burden_markdown_returns_empty() -> None:
    markdown = render_recurrent_viral_sample_burden_markdown(pd.DataFrame())

    assert "No recurrent LS sample-burden rows are available yet." in markdown


def test_render_recurrent_viral_endpoint_readiness_markdown_summarizes_rows() -> None:
    markdown = render_recurrent_viral_endpoint_readiness_markdown(
        pd.DataFrame(
            [
                {
                    "endpoint_label": "Any blood source annotation",
                    "endpoint_status": "source_annotation_supported",
                    "analysis_unit": "source-annotated beta groups",
                    "viral_neighbor_positive": 5,
                    "needed_next": "Pair TCRs with future CRC outcomes.",
                },
                {
                    "endpoint_label": "Future CRC incidence",
                    "endpoint_status": "missing_outcome_data",
                    "analysis_unit": "donors",
                    "viral_neighbor_positive": 0,
                    "needed_next": "Add longitudinal follow-up.",
                },
            ]
        )
    )

    assert markdown.startswith("# Recurrent LS clinical endpoint readiness")
    assert "Source-annotation endpoints tested: 1" in markdown
    assert "Missing donor-outcome endpoints: 1" in markdown
    assert "| Future CRC incidence | missing_outcome_data | donors | 0 |" in markdown
    assert "not donor-matched incidence" in markdown


def test_render_recurrent_viral_endpoint_readiness_markdown_returns_empty() -> None:
    markdown = render_recurrent_viral_endpoint_readiness_markdown(pd.DataFrame())

    assert "No recurrent LS clinical endpoint-readiness rows are available yet." in markdown


def test_render_clinical_overlap_markdown_summarizes_top_rows() -> None:
    markdown = render_clinical_overlap_markdown(
        candidate_clinical_overlap=_clinical_candidate_overlap(),
        clinical_clone_summary=_clinical_clone_summary(),
        clinical_group_summary=_clinical_group_summary(),
        max_rows=1,
    )

    assert markdown.startswith("# LS-vs-viral clinical overlap report")
    assert "- Validated LS clones: 2" in markdown
    assert "- LS-vs-viral candidate pairs: 2" in markdown
    assert "- Clones with exact viral CDR3-beta reuse: 1" in markdown
    assert "- Clones with structure-ready viral candidates: 1" in markdown
    assert "- MMRd CRC-associated exact-reuse clones: 1" in markdown
    assert "| exact CDR3-beta reuse | 1 | 1 | 1 | 1 | 0 | 1 | 0 | 1 | 0 |" in markdown
    assert "| 1 | RNF43-3_C5 | YFV LLWNGPMAV | exact | 1 / 0 | 1 / 0 | yes |" in markdown
    assert "EBV RPPIFIRRL" not in markdown


def test_render_clinical_overlap_markdown_returns_empty_message_without_clones() -> None:
    markdown = render_clinical_overlap_markdown(
        candidate_clinical_overlap=pd.DataFrame(),
        clinical_clone_summary=pd.DataFrame(),
        clinical_group_summary=pd.DataFrame(),
    )

    assert "No LS-vs-viral clinical overlap rows are available yet." in markdown


def test_render_clinical_overlap_markdown_rejects_nonpositive_row_count() -> None:
    with pytest.raises(ValueError, match="max_rows"):
        render_clinical_overlap_markdown(
            candidate_clinical_overlap=_clinical_candidate_overlap(),
            clinical_clone_summary=_clinical_clone_summary(),
            clinical_group_summary=_clinical_group_summary(),
            max_rows=0,
        )


def test_summarize_missing_modeling_inputs_counts_split_inputs() -> None:
    report = build_candidate_report(
        candidate_shortlist=_candidate_shortlist(),
        structure_readiness=_structure_readiness(),
    )

    missing = summarize_missing_modeling_inputs(report)

    assert list(missing.columns) == list(CANDIDATE_MISSING_INPUT_COLUMNS)
    assert missing.to_dict("records") == [
        {
            "missing_input": "full alpha/beta variable-domain sequences",
            "candidate_count": 2,
        },
        {
            "missing_input": "viral paired CDR3-alpha/beta",
            "candidate_count": 1,
        },
    ]


def test_select_top_neighbors_keeps_top_n_per_clone() -> None:
    top_neighbors = select_top_neighbors(_neighbors(), top_n_per_clone=1)

    assert list(top_neighbors.columns) == list(NEIGHBOR_TOP_COLUMNS)
    assert top_neighbors["viral_source_record"].tolist() == [
        "vdjdb:neighbor-a1",
        "vdjdb:neighbor-b1",
    ]
    assert top_neighbors["neighbor_rank"].tolist() == [1, 1]


def test_select_top_neighbors_rejects_nonpositive_top_n() -> None:
    with pytest.raises(ValueError, match="top_n_per_clone"):
        select_top_neighbors(_neighbors(), top_n_per_clone=0)


def test_summarize_neighbors_by_clone_counts_hits() -> None:
    summary = summarize_neighbors_by_clone(_neighbors())

    assert list(summary.columns) == list(NEIGHBOR_CLONE_SUMMARY_COLUMNS)
    assert summary["ls_clone_id"].tolist() == ["clone-a", "clone-b"]

    clone_a = summary.iloc[0]
    assert clone_a["neighbor_count"] == 2
    assert clone_a["closest_cdr3b_edit_distance"] == 1
    assert clone_a["best_cdr3b_edit_similarity"] == 0.95
    assert clone_a["best_peptide_edit_similarity"] == 0.8
    assert clone_a["trbv_match_count"] == 1
    assert clone_a["trbj_match_count"] == 2
    assert clone_a["unique_viral_species"] == 1
    assert clone_a["unique_viral_peptides"] == 2


def test_summarize_neighbors_by_viral_species_counts_hits() -> None:
    summary = summarize_neighbors_by_viral_species(_neighbors())

    assert list(summary.columns) == list(NEIGHBOR_VIRAL_SPECIES_SUMMARY_COLUMNS)
    assert summary["viral_antigen_species"].tolist() == ["CMV", "EBV"]

    cmv = summary.iloc[0]
    assert cmv["neighbor_count"] == 2
    assert cmv["unique_ls_clones"] == 1
    assert cmv["unique_viral_peptides"] == 2
    assert cmv["closest_cdr3b_edit_distance"] == 1
    assert cmv["median_cdr3b_edit_similarity"] == 0.925
    assert cmv["median_peptide_edit_similarity"] == 0.65


def test_build_model_input_report_returns_all_tables() -> None:
    report = build_model_input_report(_model_inputs())

    assert set(report) == {"summary", "ready", "blocked"}


def test_summarize_model_inputs_counts_status_by_context() -> None:
    summary = summarize_model_inputs(_model_inputs())

    assert list(summary.columns) == list(MODEL_INPUT_SUMMARY_COLUMNS)
    assert summary.to_dict("records") == [
        {
            "target_context": "ls",
            "model_input_status": "ready",
            "model_count": 1,
            "candidate_count": 1,
        },
        {
            "target_context": "viral",
            "model_input_status": "ready",
            "model_count": 1,
            "candidate_count": 1,
        },
        {
            "target_context": "viral",
            "model_input_status": "missing_inputs",
            "model_count": 1,
            "candidate_count": 1,
        },
    ]


def test_select_ready_model_inputs_keeps_package_paths() -> None:
    ready = select_ready_model_inputs(_model_inputs())

    assert list(ready.columns) == list(READY_MODEL_INPUT_COLUMNS)
    assert ready["model_id"].tolist() == [
        "candidate:exact:ls",
        "candidate:exact:viral",
    ]
    assert ready.iloc[0]["alphafold3_json"] == "alphafold3/exact_ls.json"
    assert ready.iloc[0]["multichain_fasta"] == "fasta/exact_ls.fasta"


def test_select_blocked_model_inputs_keeps_missing_inputs() -> None:
    blocked = select_blocked_model_inputs(_model_inputs())

    assert list(blocked.columns) == list(BLOCKED_MODEL_INPUT_COLUMNS)
    assert blocked["model_id"].tolist() == ["candidate:near:viral"]
    assert blocked.iloc[0]["cdr3a"] == ""
    assert blocked.iloc[0]["missing_inputs"] == "TCR alpha variable domain"


def test_build_model_input_report_returns_empty_schemas_without_rows() -> None:
    report = build_model_input_report(pd.DataFrame())

    assert report["summary"].empty
    assert list(report["summary"].columns) == list(MODEL_INPUT_SUMMARY_COLUMNS)
    assert report["ready"].empty
    assert list(report["ready"].columns) == list(READY_MODEL_INPUT_COLUMNS)
    assert report["blocked"].empty
    assert list(report["blocked"].columns) == list(BLOCKED_MODEL_INPUT_COLUMNS)


def test_build_top_ready_model_report_returns_all_tables() -> None:
    report = build_top_ready_model_report(_ready_model_inputs())

    assert set(report) == {"ready_pairs", "top_ready_model_inputs"}


def test_build_top_ready_model_report_selects_four_pairs_by_default() -> None:
    report = build_top_ready_model_report(_many_ready_model_inputs())

    assert report["top_ready_model_inputs"]["candidate_id"].unique().tolist() == [
        "candidate:5",
        "candidate:4",
        "candidate:3",
        "candidate:2",
    ]
    assert report["top_ready_model_inputs"]["selection_rank"].unique().tolist() == [
        1,
        2,
        3,
        4,
    ]


def test_build_ready_model_pairs_ranks_paired_ls_viral_jobs() -> None:
    pairs = build_ready_model_pairs(_ready_model_inputs(), max_pairs=1)

    assert list(pairs.columns) == list(READY_MODEL_PAIR_COLUMNS)
    assert pairs["candidate_id"].tolist() == [
        "candidate:exact",
        "candidate:medium",
    ]
    assert pairs["selection_rank"].tolist() == [1, 2]
    assert pairs["selected_for_first_batch"].tolist() == [True, False]
    assert pairs.iloc[0]["ls_model_input_id"] == "candidate_exact_ls"
    assert pairs.iloc[0]["viral_model_input_id"] == "candidate_exact_viral"
    assert pairs.iloc[0]["viral_peptide"] == "LLWNGPMAV"


def test_select_top_ready_model_inputs_keeps_selected_pairs() -> None:
    ready_model_inputs = _ready_model_inputs()
    pairs = build_ready_model_pairs(ready_model_inputs, max_pairs=1)

    top = select_top_ready_model_inputs(
        ready_model_inputs,
        pairs,
        batch_name="smoke",
    )

    assert list(top.columns) == list(TOP_READY_MODEL_INPUT_COLUMNS)
    assert top["model_id"].tolist() == [
        "candidate:exact:ls",
        "candidate:exact:viral",
    ]
    assert top["selection_rank"].tolist() == [1, 1]
    assert top["batch_name"].tolist() == ["smoke", "smoke"]


def test_build_top_ready_model_report_returns_empty_schemas_without_rows() -> None:
    report = build_top_ready_model_report(pd.DataFrame())

    assert report["ready_pairs"].empty
    assert list(report["ready_pairs"].columns) == list(READY_MODEL_PAIR_COLUMNS)
    assert report["top_ready_model_inputs"].empty
    assert list(report["top_ready_model_inputs"].columns) == list(
        TOP_READY_MODEL_INPUT_COLUMNS
    )


def test_build_benchmark_report_returns_empty_schemas_without_rows() -> None:
    report = build_benchmark_report(
        clone_summary=pd.DataFrame(),
        viral_species_summary=pd.DataFrame(),
        peptide_quantiles=pd.DataFrame(),
        baseline_metrics=pd.DataFrame(),
    )

    assert report["overview"].empty
    assert list(report["overview"].columns) == list(REPORT_OVERVIEW_COLUMNS)
    assert report["positive_clones"].empty
    assert list(report["positive_clones"].columns) == list(
        REPORT_POSITIVE_CLONE_COLUMNS
    )
    assert report["positive_viral_species"].empty
    assert list(report["positive_viral_species"].columns) == list(
        REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS
    )
    assert report["baseline_leaderboard"].empty
    assert list(report["baseline_leaderboard"].columns) == list(
        REPORT_BASELINE_LEADERBOARD_COLUMNS
    )


def test_build_neighbor_report_returns_empty_schemas_without_rows() -> None:
    report = build_neighbor_report(pd.DataFrame())

    assert report["top_neighbors"].empty
    assert list(report["top_neighbors"].columns) == list(NEIGHBOR_TOP_COLUMNS)
    assert report["clone_summary"].empty
    assert list(report["clone_summary"].columns) == list(NEIGHBOR_CLONE_SUMMARY_COLUMNS)
    assert report["viral_species_summary"].empty
    assert list(report["viral_species_summary"].columns) == list(
        NEIGHBOR_VIRAL_SPECIES_SUMMARY_COLUMNS
    )


def _clone_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _clone("clone-a", "RNF43-3", positive_count=1),
            _clone("clone-b", "BMPR2", positive_count=0),
            _clone("clone-c", "TGFBR2-4", positive_count=2),
        ]
    )


def _clone(
    clone_id: str,
    epitope: str,
    positive_count: int,
) -> dict[str, object]:
    return {
        "ls_clone_id": clone_id,
        "ls_epitope": epitope,
        "ls_hla": "HLA-A*02:01",
        "positive_count": positive_count,
        "control_count": 100,
        "total_count": positive_count + 100,
        "positive_hla_match_count": min(positive_count, 1),
        "control_hla_match_count": 100,
    }


def _viral_species_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _viral_species(1, "HBV", rows=2),
            _viral_species(1, "YFV", rows=1),
            _viral_species(0, "CMV", rows=15),
        ]
    )


def _viral_species(
    label: int,
    species: str,
    rows: int,
) -> dict[str, object]:
    return {
        "label": label,
        "example_type": "exact_cdr3b_reuse" if label else "control",
        "viral_antigen_species": species,
        "rows": rows,
        "unique_ls_clones": rows,
        "unique_viral_peptides": 1,
        "median_peptide_edit_similarity": 0.1,
    }


def _boltz_geometry() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _boltz_context("ls", "ls", "ls", "native RNF43-3", 13, 8, "5;8"),
            _boltz_context(
                "ls_tcr_on_viral_pmhc",
                "ls",
                "viral",
                "RNF43-3 TCR on YFV pMHC",
                16,
                14,
                "3;4;5;6",
                peptide="LLWNGPMAV",
                confidence=0.9616,
                iptm=0.9615,
            ),
            _boltz_context(
                "viral_tcr_on_ls_pmhc",
                "viral",
                "ls",
                "YFV TCR on RNF43-3 pMHC",
                2,
                29,
                "4;5;6;7;8",
            ),
            _boltz_context(
                "viral",
                "viral",
                "viral",
                "native YFV",
                6,
                26,
                "4;5;6;7",
                peptide="LLWNGPMAV",
            ),
        ]
    )


def _boltz_context(
    structure_context: str,
    source_tcr_context: str,
    target_pmhc_context: str,
    label: str,
    cdr3a_contacts: int,
    cdr3b_contacts: int,
    cdr3b_positions: str,
    peptide: str = "TQLARFFPI",
    confidence: float = 0.95,
    iptm: float = 0.94,
) -> dict[str, object]:
    return {
        "candidate_id": "candidate",
        "structure_context": structure_context,
        "source_tcr_context": source_tcr_context,
        "target_pmhc_context": target_pmhc_context,
        "ls_epitope": "RNF43-3",
        "viral_antigen_species": "YFV",
        "structure_label": label,
        "peptide": peptide,
        "hla": "HLA-A*02:01",
        "structure_confidence": confidence,
        "iptm": iptm,
        "cdr3a_contact_count": cdr3a_contacts,
        "cdr3b_contact_count": cdr3b_contacts,
        "cdr3b_peptide_positions": cdr3b_positions,
    }


def _boltz_pair_geometry() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "selection_rank": 1,
                "candidate_id": "candidate",
                "ls_epitope": "RNF43-3",
                "viral_antigen_species": "YFV",
                "hla": "HLA-A*02:01",
                "peptide_ca_rmsd": 0.8904,
                "cdr3b_centroid_distance": 2.7748,
            }
        ]
    )


def _boltz_contact_overlap() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "candidate_id": "candidate",
                "shared_cdr3b_peptide_positions": "5",
                "cdr3b_peptide_position_jaccard": 0.2,
            }
        ]
    )


def _boltz_cross_dock_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "selection_rank": 1,
                "structure_label": "RNF43-3 TCR on YFV pMHC",
                "iptm": 0.9615,
                "cdr3b_centroid_distance_to_native_source": 1.4445,
                "peptide_ca_rmsd_to_native_target": 0.2424,
                "cdr3b_contact_count": 14,
                "native_source_cdr3b_contact_count": 8,
                "shared_cdr3b_peptide_positions": "5",
                "cdr3b_peptide_position_jaccard_to_native_source": 0.2,
            }
        ]
    )


def _clinical_candidate_overlap() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "candidate_rank": 1,
                "ls_clone_id": "duzagac_2026:RNF43-3_C5",
                "viral_antigen_species": "YFV",
                "viral_epitope": "LLWNGPMAV",
                "exact_cdr3b_reuse": True,
                "best_cdr3b_edit_distance": 0,
                "best_cdr3b_edit_similarity": 1.0,
                "survivor_blood_count": 1,
                "previvor_blood_count": 0,
                "tumor_adca_count": 1,
                "premalignant_ta_count": 0,
                "mmrd_crc_associated": True,
            },
            {
                "candidate_rank": 2,
                "ls_clone_id": "duzagac_2026:TGFBR2-4_C1",
                "viral_antigen_species": "EBV",
                "viral_epitope": "RPPIFIRRL",
                "exact_cdr3b_reuse": False,
                "best_cdr3b_edit_distance": 1,
                "best_cdr3b_edit_similarity": 0.9,
                "survivor_blood_count": 0,
                "previvor_blood_count": 1,
                "tumor_adca_count": 0,
                "premalignant_ta_count": 1,
                "mmrd_crc_associated": False,
            },
        ]
    )


def _clinical_clone_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "ls_clone_id": "duzagac_2026:RNF43-3_C5",
                "has_exact_cdr3b_reuse": True,
                "has_structure_ready_candidate": True,
                "mmrd_crc_associated": True,
            },
            {
                "ls_clone_id": "duzagac_2026:TGFBR2-4_C1",
                "has_exact_cdr3b_reuse": False,
                "has_structure_ready_candidate": False,
                "mmrd_crc_associated": False,
            },
        ]
    )


def _clinical_group_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "exact_cdr3b_reuse_status": "exact CDR3-beta reuse",
                "clone_count": 1,
                "candidate_count_sum": 1,
                "structure_ready_clone_count": 1,
                "survivor_blood_count_sum": 1,
                "previvor_blood_count_sum": 0,
                "tumor_adca_count_sum": 1,
                "premalignant_ta_count_sum": 0,
                "mmrd_crc_associated_count": 1,
                "public_count": 0,
            },
            {
                "exact_cdr3b_reuse_status": "near-only",
                "clone_count": 1,
                "candidate_count_sum": 1,
                "structure_ready_clone_count": 0,
                "survivor_blood_count_sum": 0,
                "previvor_blood_count_sum": 1,
                "tumor_adca_count_sum": 0,
                "premalignant_ta_count_sum": 1,
                "mmrd_crc_associated_count": 0,
                "public_count": 1,
            },
        ]
    )


def _candidate_shortlist() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _candidate(
                candidate_id="candidate:near",
                tier="medium",
                triage_score=6,
                viral_species="EBV",
                viral_epitope="RPPIFIRRL",
                exact_cdr3b_reuse=False,
                same_trbv=False,
                same_trbj=True,
            ),
            _candidate(
                candidate_id="candidate:exact",
                tier="exact_vj_reuse",
                triage_score=12,
                viral_species="YFV",
                viral_epitope="LLWNGPMAV",
                exact_cdr3b_reuse=True,
                same_trbv=True,
                same_trbj=True,
            ),
            _candidate(
                candidate_id="candidate:public-cmv",
                tier="deprioritize_public_cmv",
                triage_score=4,
                viral_species="CMV",
                viral_epitope="NLVPMVATV",
                exact_cdr3b_reuse=False,
                same_trbv=False,
                same_trbj=True,
                likely_public_cmv=True,
            ),
        ]
    )


def _candidate(
    candidate_id: str,
    tier: str,
    triage_score: int,
    viral_species: str,
    viral_epitope: str,
    exact_cdr3b_reuse: bool,
    same_trbv: bool,
    same_trbj: bool,
    likely_public_cmv: bool = False,
) -> dict[str, object]:
    return {
        "candidate_id": candidate_id,
        "candidate_tier": tier,
        "triage_score": triage_score,
        "ls_clone_id": "duzagac_2026:RNF43-3_C5",
        "ls_epitope": "RNF43-3",
        "ls_peptide": "TQLARFFPI",
        "ls_hla": "HLA-A*02:01",
        "viral_antigen_species": viral_species,
        "viral_epitope": viral_epitope,
        "viral_hla": "HLA-A*02:01",
        "best_cdr3b_edit_distance": 1,
        "best_cdr3b_edit_similarity": 0.9,
        "best_peptide_edit_similarity": 0.2,
        "same_trbv": same_trbv,
        "same_trbj": same_trbj,
        "exact_cdr3b_reuse": exact_cdr3b_reuse,
        "likely_public_cmv": likely_public_cmv,
    }


def _structure_readiness() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "candidate_id": "candidate:exact",
                "chain_context_level": "paired_cdr3_with_vj",
                "tcr_pmhc_model_ready": False,
                "missing_inputs": "full alpha/beta variable-domain sequences",
            },
            {
                "candidate_id": "candidate:near",
                "chain_context_level": "beta_cdr3",
                "tcr_pmhc_model_ready": False,
                "missing_inputs": "viral paired CDR3-alpha/beta",
            },
            {
                "candidate_id": "candidate:public-cmv",
                "chain_context_level": "paired_cdr3",
                "tcr_pmhc_model_ready": False,
                "missing_inputs": "full alpha/beta variable-domain sequences",
            },
        ]
    )


def _peptide_quantiles() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _peptide_quantile(1, median=0.1),
            _peptide_quantile(0, median=0.3),
        ]
    )


def _peptide_quantile(label: int, median: float) -> dict[str, object]:
    return {
        "label": label,
        "example_type": "exact_cdr3b_reuse" if label else "control",
        "rows": 1,
        "same_length_count": 1,
        "peptide_edit_similarity_min": median,
        "peptide_edit_similarity_q25": median,
        "peptide_edit_similarity_median": median,
        "peptide_edit_similarity_q75": median,
        "peptide_edit_similarity_max": median,
        "peptide_identity_median": 0,
    }


def _model_inputs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _model_input(
                "candidate:near:viral",
                candidate_id="candidate:near",
                target_context="viral",
                triage_score=6,
                status="missing_inputs",
                missing_inputs="TCR alpha variable domain",
                cdr3a="",
                alphafold3_json="",
                multichain_fasta="",
            ),
            _model_input(
                "candidate:exact:viral",
                candidate_id="candidate:exact",
                target_context="viral",
                triage_score=12,
                alphafold3_json="alphafold3/exact_viral.json",
                multichain_fasta="fasta/exact_viral.fasta",
            ),
            _model_input(
                "candidate:exact:ls",
                candidate_id="candidate:exact",
                target_context="ls",
                triage_score=12,
                alphafold3_json="alphafold3/exact_ls.json",
                multichain_fasta="fasta/exact_ls.fasta",
            ),
        ]
    )


def _ready_model_inputs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _model_input(
                "candidate:medium:viral",
                candidate_id="candidate:medium",
                target_context="viral",
                triage_score=8,
                alphafold3_json="alphafold3/medium_viral.json",
                multichain_fasta="fasta/medium_viral.fasta",
            ),
            _model_input(
                "candidate:exact:viral",
                candidate_id="candidate:exact",
                target_context="viral",
                triage_score=12,
                alphafold3_json="alphafold3/exact_viral.json",
                multichain_fasta="fasta/exact_viral.fasta",
                peptide="LLWNGPMAV",
                target_label="YFV",
            ),
            _model_input(
                "candidate:exact:ls",
                candidate_id="candidate:exact",
                target_context="ls",
                triage_score=12,
                alphafold3_json="alphafold3/exact_ls.json",
                multichain_fasta="fasta/exact_ls.fasta",
            ),
            _model_input(
                "candidate:unpaired:ls",
                candidate_id="candidate:unpaired",
                target_context="ls",
                triage_score=10,
                alphafold3_json="alphafold3/unpaired_ls.json",
                multichain_fasta="fasta/unpaired_ls.fasta",
            ),
            _model_input(
                "candidate:medium:ls",
                candidate_id="candidate:medium",
                target_context="ls",
                triage_score=8,
                alphafold3_json="alphafold3/medium_ls.json",
                multichain_fasta="fasta/medium_ls.fasta",
            ),
        ]
    )


def _many_ready_model_inputs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _model_input(
                f"{candidate_id}:{target_context}",
                candidate_id=candidate_id,
                target_context=target_context,
                triage_score=triage_score,
                alphafold3_json=f"alphafold3/{candidate_id}_{target_context}.json",
                multichain_fasta=f"fasta/{candidate_id}_{target_context}.fasta",
            )
            for triage_score in range(1, 6)
            for target_context in ("ls", "viral")
            for candidate_id in [f"candidate:{triage_score}"]
        ]
    )


def _model_input(
    model_id: str,
    candidate_id: str,
    target_context: str,
    triage_score: int,
    alphafold3_json: str,
    multichain_fasta: str,
    status: str = "ready",
    missing_inputs: str = "",
    cdr3a: str = "CATDANMYSGGGADGLTF",
    peptide: str = "TQLARFFPI",
    target_label: str = "RNF43-3",
) -> dict[str, object]:
    return {
        "model_id": model_id,
        "model_input_id": model_id.replace(":", "_"),
        "candidate_id": candidate_id,
        "target_context": target_context,
        "candidate_tier": "exact_vj_reuse",
        "triage_score": triage_score,
        "ls_clone_id": "duzagac_2026:RNF43-3_C5",
        "ls_epitope": "RNF43-3",
        "viral_antigen_species": "YFV",
        "target_label": target_label,
        "peptide": peptide,
        "hla": "HLA-A*02:01",
        "cdr3a": cdr3a,
        "trav": "TRAV17",
        "traj": "TRAJ45",
        "cdr3b": "CASSVAAGSSYEQYF",
        "trbv": "TRBV9",
        "trbj": "TRBJ2-7",
        "model_input_status": status,
        "missing_inputs": missing_inputs,
        "alphafold3_json": alphafold3_json,
        "multichain_fasta": multichain_fasta,
    }


def _baseline_metrics() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _baseline_metric("score_peptide_edit_similarity", average_precision=0.4),
            _baseline_metric("score_peptide_identity", average_precision=0.6),
            _baseline_metric("score_cdr3b_edit_similarity", average_precision=1.0),
        ]
    )


def _deng_boltz_native_overlap() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "selection_rank": 1,
                "candidate_id": "candidate:sars",
                "ls_clone_id": "clone-sars",
                "ls_epitope": "RNF43-3",
                "viral_antigen_species": "SARS-CoV-2",
                "sample_count": 1,
                "cdr3b_peptide_position_jaccard": 0.5,
                "cdr3b_position_pair_jaccard": 0.091,
            },
            {
                "selection_rank": 2,
                "candidate_id": "candidate:cmv",
                "ls_clone_id": "clone-cmv",
                "ls_epitope": "RNF43-3",
                "viral_antigen_species": "CMV",
                "sample_count": 3,
                "cdr3b_peptide_position_jaccard": 1.0,
                "cdr3b_position_pair_jaccard": 0.444,
            },
        ]
    )


def _deng_boltz_cross_dock_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _deng_boltz_cross_dock_row(
                "candidate:sars",
                "ls_tcr_on_viral_pmhc",
                iptm=0.773,
                peptide_j=0.4,
                pair_j=0.214,
            ),
            _deng_boltz_cross_dock_row(
                "candidate:sars",
                "viral_tcr_on_ls_pmhc",
                iptm=0.952,
                peptide_j=0.333,
                pair_j=0.182,
            ),
            _deng_boltz_cross_dock_row(
                "candidate:cmv",
                "ls_tcr_on_viral_pmhc",
                iptm=0.913,
                peptide_j=0.8,
                pair_j=0.133,
            ),
            _deng_boltz_cross_dock_row(
                "candidate:cmv",
                "viral_tcr_on_ls_pmhc",
                iptm=0.946,
                peptide_j=1.0,
                pair_j=0.273,
            ),
        ]
    )


def _deng_boltz_cross_dock_row(
    candidate_id: str,
    structure_context: str,
    iptm: float,
    peptide_j: float,
    pair_j: float,
) -> dict[str, object]:
    return {
        "candidate_id": candidate_id,
        "structure_context": structure_context,
        "iptm": iptm,
        "cdr3b_peptide_position_jaccard_to_native_source": peptide_j,
        "cdr3b_position_pair_jaccard_to_native_source": pair_j,
    }


def _baseline_metric(
    score_name: str,
    average_precision: float,
) -> dict[str, object]:
    return {
        "score_name": score_name,
        "rows": 3,
        "positives": 1,
        "negatives": 2,
        "average_precision": average_precision,
        "roc_auc": average_precision,
        "precision_at_positives": average_precision,
        "positive_median": 0.9,
        "negative_median": 0.3,
        "positive_max": 0.9,
        "negative_max": 0.4,
    }


def _neighbors() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _neighbor(
                "neighbor-a1",
                clone_id="clone-a",
                species="CMV",
                epitope="NLVPMVATV",
                rank=1,
                cdr3b_distance=1,
                cdr3b_similarity=0.95,
                peptide_similarity=0.5,
                trbv_match=True,
                trbj_match=True,
            ),
            _neighbor(
                "neighbor-a2",
                clone_id="clone-a",
                species="CMV",
                epitope="TQLVRFFPI",
                rank=2,
                cdr3b_distance=2,
                cdr3b_similarity=0.9,
                peptide_similarity=0.8,
                trbv_match=False,
                trbj_match=True,
            ),
            _neighbor(
                "neighbor-b1",
                clone_id="clone-b",
                species="EBV",
                epitope="GLCTLVAML",
                rank=1,
                cdr3b_distance=3,
                cdr3b_similarity=0.7,
                peptide_similarity=0.2,
                trbv_match=False,
                trbj_match=False,
            ),
        ]
    )


def _neighbor(
    neighbor_id: str,
    clone_id: str,
    species: str,
    epitope: str,
    rank: int,
    cdr3b_distance: int,
    cdr3b_similarity: float,
    peptide_similarity: float,
    trbv_match: bool,
    trbj_match: bool,
) -> dict[str, object]:
    return {
        "neighbor_id": neighbor_id,
        "ls_clone_id": clone_id,
        "ls_epitope": "RNF43-3",
        "ls_hla": "HLA-A*02:01",
        "neighbor_rank": rank,
        "viral_antigen_species": species,
        "viral_epitope": epitope,
        "viral_peptide": epitope,
        "viral_source_record": f"vdjdb:{neighbor_id}",
        "viral_hla": "HLA-A*02:01",
        "cdr3b_edit_distance": cdr3b_distance,
        "cdr3b_edit_similarity": cdr3b_similarity,
        "trbv_match": trbv_match,
        "trbj_match": trbj_match,
        "peptide_edit_similarity": peptide_similarity,
    }
