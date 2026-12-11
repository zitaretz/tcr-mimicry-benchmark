import pandas as pd
import pytest

from tcrmimicry.clinical import (
    CANDIDATE_CLINICAL_OVERLAP_COLUMNS,
    CLINICAL_CLONE_SUMMARY_COLUMNS,
    CLINICAL_GROUP_SUMMARY_COLUMNS,
    CLINICAL_SOURCE_ENRICHMENT_COLUMNS,
    RECURRENT_VIRAL_BETA_GROUP_COLUMNS,
    RECURRENT_VIRAL_CLINICAL_COLUMNS,
    RECURRENT_VIRAL_ENDPOINT_READINESS_COLUMNS,
    RECURRENT_VIRAL_EPITOPE_SENSITIVITY_COLUMNS,
    RECURRENT_VIRAL_FEATURE_ENRICHMENT_COLUMNS,
    RECURRENT_VIRAL_FEATURE_SUPPORT_COLUMNS,
    RECURRENT_VIRAL_SAMPLE_BURDEN_COLUMNS,
    RECURRENT_VIRAL_SAMPLE_SENSITIVITY_COLUMNS,
    RECURRENT_VIRAL_SPECIES_SENSITIVITY_COLUMNS,
    RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS,
    RECURRENT_VIRAL_TARGET_COLUMNS,
    RECURRENT_VIRAL_TARGET_SENSITIVITY_COLUMNS,
    RECURRENT_VIRAL_VDJDB_SENSITIVITY_COLUMNS,
    STRUCTURE_CLINICAL_CONTEXT_COLUMNS,
    STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS,
    STRUCTURE_DECOY_CLONE_CLINICAL_CONTEXT_COLUMNS,
    STRUCTURE_DECOY_CLONE_DECISION_COLUMNS,
    STRUCTURE_DECOY_EVIDENCE_ATLAS_COLUMNS,
    build_candidate_clinical_overlap,
    build_clinical_clone_summary,
    build_clinical_overlap_report,
    build_clinical_source_enrichment,
    build_recurrent_viral_beta_group_summary,
    build_recurrent_viral_endpoint_readiness,
    build_recurrent_viral_epitope_sensitivity,
    build_recurrent_viral_feature_enrichment,
    build_recurrent_viral_feature_support,
    build_recurrent_viral_neighbor_clinical_summary,
    build_recurrent_viral_sample_burden,
    build_recurrent_viral_sample_sensitivity,
    build_recurrent_viral_species_sensitivity,
    build_recurrent_viral_stratified_null,
    build_recurrent_viral_target_sensitivity,
    build_recurrent_viral_target_summary,
    build_recurrent_viral_vdjdb_sensitivity,
    build_structure_clinical_context,
    build_structure_decoy_clinical_context,
    build_structure_decoy_clone_clinical_context,
    build_structure_decoy_clone_decisions,
    build_structure_decoy_evidence_atlas,
    build_unified_structure_decoy_clinical_context,
    summarize_clinical_groups,
)
from tcrmimicry.matches import recurrent_clonotype_row_id


def test_build_clinical_overlap_report_returns_all_tables() -> None:
    report = build_clinical_overlap_report(_candidate_shortlist(), _validated_tcrs())

    assert set(report) == {
        "candidate_clinical_overlap",
        "clinical_clone_summary",
        "clinical_group_summary",
    }


def test_build_candidate_clinical_overlap_adds_ls_counts_to_candidates() -> None:
    overlap = build_candidate_clinical_overlap(_candidate_shortlist(), _validated_tcrs())

    assert list(overlap.columns) == list(CANDIDATE_CLINICAL_OVERLAP_COLUMNS)
    assert overlap["candidate_rank"].tolist() == [1, 2]
    assert overlap["ls_clone_id"].tolist() == [
        "duzagac_2026:RNF43-3_C5",
        "duzagac_2026:TGFBR2-4_C2",
    ]
    assert overlap["survivor_blood_count"].tolist() == [3, 1]
    assert overlap["tumor_adca_count"].tolist() == [1, 0]


def test_build_clinical_clone_summary_keeps_non_candidate_clones() -> None:
    summary = build_clinical_clone_summary(_validated_tcrs(), _candidate_shortlist())

    assert list(summary.columns) == list(CLINICAL_CLONE_SUMMARY_COLUMNS)
    assert summary["ls_clone_id"].tolist() == [
        "duzagac_2026:RNF43-3_C5",
        "duzagac_2026:TGFBR2-4_C2",
        "duzagac_2026:MSH3_C1",
    ]
    assert summary["has_viral_candidate"].tolist() == [True, True, False]
    assert summary["candidate_count"].tolist() == [1, 1, 0]
    assert summary["exact_cdr3b_reuse_count"].tolist() == [1, 0, 0]
    assert summary.loc[0, "best_viral_antigen_species"] == "YFV"
    assert summary.loc[2, "best_viral_antigen_species"] == ""


def test_summarize_clinical_groups_compares_candidate_and_non_candidate_clones() -> None:
    summary = summarize_clinical_groups(
        build_clinical_clone_summary(_validated_tcrs(), _candidate_shortlist())
    )

    assert list(summary.columns) == list(CLINICAL_GROUP_SUMMARY_COLUMNS)
    assert summary["exact_cdr3b_reuse_status"].tolist() == [
        "with_exact_cdr3b_reuse",
        "near_only",
    ]
    assert summary["clone_count"].tolist() == [1, 2]
    assert summary["candidate_count_sum"].tolist() == [1, 1]
    assert summary["structure_ready_clone_count"].tolist() == [1, 1]
    assert summary["survivor_blood_count_sum"].tolist() == [3, 3]
    assert summary["premalignant_ta_count_sum"].tolist() == [0, 5]
    assert summary["mmrd_crc_associated_count"].tolist() == [1, 0]


def test_build_candidate_clinical_overlap_returns_empty_schema_without_rows() -> None:
    overlap = build_candidate_clinical_overlap(pd.DataFrame(), _validated_tcrs())

    assert overlap.empty
    assert list(overlap.columns) == list(CANDIDATE_CLINICAL_OVERLAP_COLUMNS)


def test_build_structure_clinical_context_adds_boltz_metrics_to_candidates() -> None:
    context = build_structure_clinical_context(
        candidate_clinical_overlap=build_candidate_clinical_overlap(
            _candidate_shortlist(),
            _validated_tcrs(),
        ),
        pair_geometry=_pair_geometry(),
        contact_overlap=_contact_overlap(),
        cross_dock_contact_summary=_cross_dock_contact_summary(),
    )

    assert list(context.columns) == list(STRUCTURE_CLINICAL_CONTEXT_COLUMNS)
    assert context["candidate_id"].tolist() == [
        "ls_viral_candidate:exact",
        "ls_viral_candidate:near",
    ]

    exact = context.iloc[0]
    assert bool(exact["native_pair_completed"]) is True
    assert exact["structure_selection_rank"] == 1
    assert exact["native_peptide_ca_rmsd"] == 0.89
    assert exact["native_cdr3b_peptide_position_jaccard"] == 0.2
    assert exact["ls_tcr_on_viral_iptm"] == 0.96
    assert exact[
        "ls_tcr_on_viral_cdr3b_peptide_position_jaccard_to_native_source"
    ] == 0.6
    assert exact["viral_tcr_on_ls_iptm"] == 0.94
    assert exact["cross_dock_completed_count"] == 2
    assert exact["survivor_blood_count"] == 3
    assert bool(exact["mmrd_crc_associated"]) is True

    unmodeled = context.iloc[1]
    assert bool(unmodeled["native_pair_completed"]) is False
    assert unmodeled["cross_dock_completed_count"] == 0
    assert pd.isna(unmodeled["structure_selection_rank"])
    assert unmodeled["native_peptide_ca_rmsd"] == ""
    assert unmodeled["viral_tcr_on_ls_iptm"] == ""


def test_build_structure_clinical_context_returns_empty_schema_without_rows() -> None:
    context = build_structure_clinical_context(
        candidate_clinical_overlap=pd.DataFrame(),
        pair_geometry=pd.DataFrame(),
        contact_overlap=pd.DataFrame(),
        cross_dock_contact_summary=pd.DataFrame(),
    )

    assert context.empty
    assert list(context.columns) == list(STRUCTURE_CLINICAL_CONTEXT_COLUMNS)


def test_build_structure_decoy_clinical_context_summarizes_specificity() -> None:
    structure_context = build_structure_clinical_context(
        candidate_clinical_overlap=build_candidate_clinical_overlap(
            _candidate_shortlist(),
            _validated_tcrs(),
        ),
        pair_geometry=_pair_geometry(),
        contact_overlap=_contact_overlap(),
        cross_dock_contact_summary=_cross_dock_contact_summary(),
    )

    context = build_structure_decoy_clinical_context(
        structure_clinical_context=structure_context,
        boltz_decoy_null=_boltz_decoy_null(),
    )

    assert list(context.columns) == list(STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS)
    assert context["candidate_id"].tolist() == [
        "ls_viral_candidate:exact",
        "ls_viral_candidate:near",
    ]

    exact = context.iloc[0]
    assert exact["boltz_decoy_signal"] == "some_observed_decoy_ge"
    assert exact["decoy_group_count"] == 2
    assert exact["completed_decoy_count"] == 3
    assert exact["observed_decoy_group_count"] == 2
    assert exact["observed_beat_all_decoy_count"] == 1
    assert exact["min_observed_iptm_minus_decoy_median"] == -0.02
    assert exact["min_observed_iptm_minus_decoy_max"] == pytest.approx(-0.01)
    assert exact["tumor_adca_count"] == 1

    near = context.iloc[1]
    assert near["boltz_decoy_signal"] == "decoys_only"
    assert near["observed_decoy_group_count"] == 0
    assert pd.isna(near["min_observed_iptm_minus_decoy_max"])


def test_build_structure_decoy_clinical_context_returns_empty_schema() -> None:
    context = build_structure_decoy_clinical_context(
        structure_clinical_context=pd.DataFrame(),
        boltz_decoy_null=pd.DataFrame(),
    )

    assert context.empty
    assert list(context.columns) == list(STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS)


def test_build_unified_structure_decoy_clinical_context_appends_followup_batch() -> None:
    shortlist = pd.concat(
        [
            _candidate_shortlist(),
            pd.DataFrame(
                [
                    _candidate(
                        "ls_viral_candidate:followup",
                        "duzagac_2026:MSH3_C1",
                        "MSH3",
                        "CMV",
                        "FLLALWECSL",
                    )
                ]
            ),
        ],
        ignore_index=True,
    )
    candidate_context = build_candidate_clinical_overlap(shortlist, _validated_tcrs())
    first_batch_context = build_structure_decoy_clinical_context(
        structure_clinical_context=build_structure_clinical_context(
            candidate_clinical_overlap=build_candidate_clinical_overlap(
                _candidate_shortlist(),
                _validated_tcrs(),
            ),
            pair_geometry=_pair_geometry(),
            contact_overlap=_contact_overlap(),
            cross_dock_contact_summary=_cross_dock_contact_summary(),
        ),
        boltz_decoy_null=_boltz_decoy_null(),
    )
    followup_decoy_null = pd.DataFrame(
        [
            {
                "selection_rank": 1,
                "candidate_id": "ls_viral_candidate:followup",
                "decoy_kind": "ls_tcr_on_decoy_viral_pmhc",
                "observed_cross_dock_completed": True,
                "completed_decoy_count": 2,
                "iptm_decoys_ge_observed": 0,
                "observed_iptm": 0.91,
                "decoy_iptm_max": 0.88,
                "observed_iptm_minus_decoy_median": 0.04,
            }
        ]
    )

    context = build_unified_structure_decoy_clinical_context(
        first_batch_decoy_context=first_batch_context,
        candidate_clinical_overlap=candidate_context,
        additional_boltz_decoy_null=followup_decoy_null,
    )

    assert list(context.columns) == list(STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS)
    assert context["candidate_id"].tolist() == [
        "ls_viral_candidate:exact",
        "ls_viral_candidate:near",
        "ls_viral_candidate:followup",
    ]

    followup = context.iloc[2]
    assert followup["viral_epitope"] == "FLLALWECSL"
    assert followup["structure_selection_rank"] == 1
    assert bool(followup["native_pair_completed"]) is True
    assert followup["observed_decoy_group_count"] == 1
    assert followup["min_observed_iptm_minus_decoy_max"] == pytest.approx(0.03)


def test_build_structure_decoy_clone_clinical_context_deduplicates_clones() -> None:
    clone_summary = build_clinical_clone_summary(
        validated_tcrs=_validated_tcrs(),
        candidate_shortlist=_candidate_shortlist(),
    )
    decoy_context = build_structure_decoy_clinical_context(
        structure_clinical_context=build_structure_clinical_context(
            candidate_clinical_overlap=build_candidate_clinical_overlap(
                _candidate_shortlist(),
                _validated_tcrs(),
            ),
            pair_geometry=_pair_geometry(),
            contact_overlap=_contact_overlap(),
            cross_dock_contact_summary=_cross_dock_contact_summary(),
        ),
        boltz_decoy_null=_boltz_decoy_null(),
    )

    context = build_structure_decoy_clone_clinical_context(
        clinical_clone_summary=clone_summary,
        structure_decoy_clinical_context=decoy_context,
    )

    assert list(context.columns) == list(
        STRUCTURE_DECOY_CLONE_CLINICAL_CONTEXT_COLUMNS
    )
    assert context["ls_clone_id"].tolist() == [
        "duzagac_2026:RNF43-3_C5",
        "duzagac_2026:TGFBR2-4_C2",
        "duzagac_2026:MSH3_C1",
    ]

    exact = context.iloc[0]
    assert exact["boltz_decoy_signal"] == "some_observed_decoy_ge"
    assert exact["best_decoy_viral_antigen_species"] == "YFV"
    assert exact["decoy_candidate_count"] == 1
    assert exact["observed_decoy_candidate_count"] == 1
    assert exact["beat_all_decoy_candidate_count"] == 0
    assert exact["observed_decoy_group_count"] == 2
    assert exact["completed_decoy_count"] == 3

    untested = context.iloc[2]
    assert untested["boltz_decoy_signal"] == "not_tested"
    assert untested["best_decoy_viral_antigen_species"] == ""
    assert untested["decoy_candidate_count"] == 0
    assert untested["survivor_blood_count"] == 2


def test_build_structure_decoy_clone_clinical_context_returns_empty_schema() -> None:
    context = build_structure_decoy_clone_clinical_context(
        clinical_clone_summary=pd.DataFrame(),
        structure_decoy_clinical_context=pd.DataFrame(),
    )

    assert context.empty
    assert list(context.columns) == list(
        STRUCTURE_DECOY_CLONE_CLINICAL_CONTEXT_COLUMNS
    )


def test_build_structure_decoy_clone_decisions_distills_support_calls() -> None:
    decisions = build_structure_decoy_clone_decisions(
        pd.DataFrame(
            {
                "ls_clone_id": [
                    "duzagac_2026:RNF43-3_C5",
                    "duzagac_2026:RNF43-3_C1",
                    "duzagac_2026:RNF43-3_C6",
                    "duzagac_2026:MSH3_C1",
                ],
                "ls_epitope": ["RNF43-3", "RNF43-3", "RNF43-3", "MSH3"],
                "ls_hla": ["HLA-A*02:01"] * 4,
                "boltz_decoy_signal": [
                    "all_observed_beat_decoys",
                    "some_observed_decoy_ge",
                    "decoys_only",
                    "not_tested",
                ],
                "best_decoy_candidate_rank": [1, 2, 19, ""],
                "best_decoy_viral_antigen_species": ["YFV", "SARS-CoV-2", "CMV", ""],
                "best_decoy_viral_epitope": [
                    "LLWNGPMAV",
                    "LLYDANYFL",
                    "NLVPMVATV",
                    "",
                ],
                "decoy_candidate_count": [1, 2, 1, 0],
                "observed_decoy_candidate_count": [1, 2, 0, 0],
                "beat_all_decoy_candidate_count": [1, 0, 0, 0],
                "candidate_count": [1, 3, 1, 1],
                "completed_decoy_count": [3, 6, 3, 0],
                "survivor_blood_count": [0, 5, 1, 0],
                "previvor_blood_count": [0, 1, 5, 3],
                "tumor_adca_count": [0, 1, 0, 0],
                "premalignant_ta_count": [0, 0, 0, 0],
                "mmrd_crc_associated": [True, False, False, False],
                "is_public": [False, True, True, True],
                "is_dual_reactive": [False, False, False, False],
                "has_exact_cdr3b_reuse": [True, True, False, False],
                "best_candidate_rank": [1, 2, 19, 20],
            }
        )
    )

    assert list(decisions.columns) == list(STRUCTURE_DECOY_CLONE_DECISION_COLUMNS)
    assert decisions["support_call"].tolist() == [
        "observed_beats_decoys",
        "observed_contested",
        "decoys_only",
        "not_tested",
    ]

    supported = decisions.iloc[0]
    assert supported["support_rank"] == 0
    assert supported["best_tested_viral_antigen_species"] == "YFV"
    assert supported["tested_candidate_count"] == 1
    assert supported["supported_candidate_count"] == 1

    not_tested = decisions.iloc[3]
    assert not_tested["best_tested_viral_antigen_species"] == ""
    assert not_tested["survivor_previvor_blood_count"] == 3
    assert not_tested["tumor_ta_count"] == 0


def test_build_structure_decoy_clone_decisions_returns_empty_schema() -> None:
    decisions = build_structure_decoy_clone_decisions(pd.DataFrame())

    assert decisions.empty
    assert list(decisions.columns) == list(STRUCTURE_DECOY_CLONE_DECISION_COLUMNS)


def test_build_structure_decoy_evidence_atlas_preserves_direction_margins() -> None:
    decoy_context = build_structure_decoy_clinical_context(
        structure_clinical_context=build_structure_clinical_context(
            candidate_clinical_overlap=build_candidate_clinical_overlap(
                _candidate_shortlist(),
                _validated_tcrs(),
            ),
            pair_geometry=_pair_geometry(),
            contact_overlap=_contact_overlap(),
            cross_dock_contact_summary=_cross_dock_contact_summary(),
        ),
        boltz_decoy_null=_boltz_decoy_null(),
    )

    atlas = build_structure_decoy_evidence_atlas(
        structure_decoy_clinical_context=decoy_context,
        boltz_decoy_null=_boltz_decoy_null(),
    )

    assert list(atlas.columns) == list(STRUCTURE_DECOY_EVIDENCE_ATLAS_COLUMNS)
    assert atlas["support_call"].tolist() == [
        "observed_contested",
        "decoys_only",
    ]

    contested = atlas.iloc[0]
    assert contested["observed_direction_count"] == 2
    assert contested["supported_direction_count"] == 1
    assert contested["contested_direction_count"] == 1
    assert contested["best_observed_iptm_margin"] == 0.03
    assert contested["worst_observed_iptm_margin"] == -0.02
    assert contested["ls_tcr_on_viral_iptm"] == 0.96
    assert contested["ls_tcr_on_viral_decoy_iptm_median"] == 0.93
    assert contested["ls_tcr_on_viral_cdr3b_jaccard"] == 0.2
    assert contested["viral_tcr_on_ls_iptm_margin"] == -0.02
    assert contested["survivor_previvor_blood_count"] == 4
    assert contested["tumor_ta_count"] == 1
    assert bool(contested["mmrd_crc_associated"]) is True

    decoys_only = atlas.iloc[1]
    assert decoys_only["candidate_rank"] == 2
    assert decoys_only["observed_direction_count"] == 0
    assert pd.isna(decoys_only["best_observed_iptm_margin"])


def test_build_clinical_source_enrichment_compares_to_recurrent_background() -> None:
    enrichment = build_clinical_source_enrichment(
        recurrent_clonotypes=pd.DataFrame(
            [
                _source_counts("rec:a", survivor=8, previvor=2),
                _source_counts("rec:b", survivor=2, premalignant=2),
                _source_counts("rec:c", tumor=1),
            ]
        ),
        clinical_clone_summary=pd.DataFrame(
            [
                _clinical_source_clone(
                    "ls:a",
                    survivor=3,
                    previvor=1,
                    exact=True,
                    structure_ready=True,
                ),
                _clinical_source_clone(
                    "ls:b",
                    survivor=1,
                    premalignant=1,
                    structure_ready=True,
                ),
                _clinical_source_clone("ls:c"),
            ]
        ),
        structure_decoy_clone_context=pd.DataFrame(
            [
                _structure_decoy_source_clone(
                    "ls:a",
                    survivor=3,
                    previvor=1,
                    observed=1,
                    beat_all=1,
                ),
                _structure_decoy_source_clone(
                    "ls:b",
                    survivor=1,
                    premalignant=1,
                ),
            ]
        ),
    )

    assert list(enrichment.columns) == list(CLINICAL_SOURCE_ENRICHMENT_COLUMNS)
    assert enrichment["group_id"].tolist() == [
        "all_recurrent_clonotypes",
        "validated_table_s7",
        "exact_viral_cdr3b_reuse",
        "structure_ready",
        "boltz_decoy_tested",
        "boltz_observed_cross_dock",
        "boltz_observed_beats_decoys",
    ]
    assert enrichment.loc[0, "blood_count_sum"] == 12
    assert enrichment.loc[0, "tissue_count_sum"] == 3

    observed = enrichment.loc[
        enrichment["group_id"].eq("boltz_observed_cross_dock")
    ].iloc[0]
    assert observed["clone_count"] == 1
    assert observed["blood_count_sum"] == 4
    assert observed["tissue_count_sum"] == 0
    assert observed["blood_fraction"] == 1
    assert 0 <= observed["fisher_p_vs_recurrent"] <= 1


def test_build_clinical_source_enrichment_returns_empty_schema() -> None:
    enrichment = build_clinical_source_enrichment(
        recurrent_clonotypes=pd.DataFrame(),
        clinical_clone_summary=pd.DataFrame(),
        structure_decoy_clone_context=pd.DataFrame(),
    )

    assert enrichment.empty
    assert list(enrichment.columns) == list(CLINICAL_SOURCE_ENRICHMENT_COLUMNS)


def test_build_recurrent_viral_neighbor_clinical_summary_flags_broad_hits() -> None:
    recurrent = _recurrent_clinical_clonotypes()
    first_id = recurrent_clonotype_row_id(recurrent.iloc[0].to_dict())

    summary = build_recurrent_viral_neighbor_clinical_summary(
        recurrent_clonotypes=recurrent,
        recurrent_viral_neighbors=pd.DataFrame(
            [
                {
                    "neighbor_id": "neighbor:1",
                    "neighbor_rank": 1,
                    "ls_recurrent_id": first_id,
                    "viral_source_record": "vdjdb:1",
                    "viral_antigen_species": "YFV",
                    "viral_epitope": "LLWNGPMAV",
                    "cdr3b_match": True,
                    "cdr3b_edit_distance": 0,
                    "cdr3b_edit_similarity": 1.0,
                    "peptide_edit_similarity": 0.1,
                }
            ]
        ),
        ls_epitopes=_ls_epitopes(),
    )

    assert list(summary.columns) == list(RECURRENT_VIRAL_CLINICAL_COLUMNS)
    assert summary["has_viral_neighbor"].tolist() == [True, False]
    assert summary["has_exact_viral_cdr3b_reuse"].tolist() == [True, False]
    assert summary.loc[0, "viral_neighbor_count"] == 1
    assert summary.loc[0, "best_viral_antigen_species"] == "YFV"
    assert summary.loc[1, "best_viral_antigen_species"] == ""


def test_build_recurrent_viral_feature_enrichment_compares_neighbor_background() -> None:
    summary = build_recurrent_viral_neighbor_clinical_summary(
        recurrent_clonotypes=_recurrent_clinical_clonotypes(),
        recurrent_viral_neighbors=pd.DataFrame(
            [
                {
                    "neighbor_id": "neighbor:1",
                    "neighbor_rank": 1,
                    "ls_recurrent_id": recurrent_clonotype_row_id(
                        _recurrent_clinical_clonotypes().iloc[0].to_dict()
                    ),
                    "viral_source_record": "vdjdb:1",
                    "viral_antigen_species": "YFV",
                    "viral_epitope": "LLWNGPMAV",
                    "cdr3b_match": False,
                    "cdr3b_edit_distance": 1,
                    "cdr3b_edit_similarity": 0.92,
                    "peptide_edit_similarity": 0.1,
                }
            ]
        ),
        ls_epitopes=_ls_epitopes(),
    )

    enrichment = build_recurrent_viral_feature_enrichment(summary)

    assert list(enrichment.columns) == list(RECURRENT_VIRAL_FEATURE_ENRICHMENT_COLUMNS)
    assert enrichment["feature_id"].tolist() == [
        "survivor_blood",
        "previvor_blood",
        "any_blood",
        "adca_or_ta",
        "mmrd_crc",
        "public",
        "dual_reactive",
        "expanded",
    ]
    survivor = enrichment.loc[enrichment["feature_id"].eq("survivor_blood")].iloc[0]
    assert survivor["viral_neighbor_positive"] == 1
    assert survivor["viral_neighbor_total"] == 1
    assert survivor["viral_neighbor_fraction"] == 1
    assert 0 <= survivor["fisher_p"] <= 1


def test_build_recurrent_viral_feature_enrichment_returns_empty_schema() -> None:
    enrichment = build_recurrent_viral_feature_enrichment(pd.DataFrame())

    assert enrichment.empty
    assert list(enrichment.columns) == list(RECURRENT_VIRAL_FEATURE_ENRICHMENT_COLUMNS)


def test_build_recurrent_viral_stratified_null_shuffles_matched_strata() -> None:
    null = build_recurrent_viral_stratified_null(
        _recurrent_viral_null_summary(),
        permutation_count=20,
        random_state=1,
    )

    assert list(null.columns) == list(RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS)
    assert null["feature_id"].tolist() == [
        "survivor_blood",
        "previvor_blood",
        "any_blood",
        "adca_or_ta",
        "mmrd_crc",
        "dual_reactive",
    ]
    assert null["viral_neighbor_total"].unique().tolist() == [3]
    assert null["stratum_count"].unique().tolist() == [3]
    assert null["variable_stratum_count"].unique().tolist() == [2]
    assert null["permutation_count"].unique().tolist() == [20]

    survivor = null.loc[null["feature_id"].eq("survivor_blood")].iloc[0]
    assert survivor["observed_positive"] == 1
    assert survivor["observed_fraction"] == 1 / 3
    assert 0 <= survivor["empirical_p_ge"] <= 1


def test_build_recurrent_viral_stratified_null_returns_empty_schema() -> None:
    null = build_recurrent_viral_stratified_null(pd.DataFrame())

    assert null.empty
    assert list(null.columns) == list(RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS)


def test_build_recurrent_viral_stratified_null_rejects_nonpositive_permutations() -> None:
    with pytest.raises(ValueError, match="permutation_count"):
        build_recurrent_viral_stratified_null(
            _recurrent_viral_null_summary(),
            permutation_count=0,
        )


def test_build_recurrent_viral_beta_group_summary_collapses_repeats() -> None:
    summary = build_recurrent_viral_beta_group_summary(
        pd.DataFrame(
            [
                _recurrent_viral_beta_row(
                    sample_id="S1",
                    cdr3a="CAVONE",
                    survivor=5,
                    neighbor_count=4,
                    nearest_distance=0,
                    best_similarity=1.0,
                    has_exact=True,
                ),
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    cdr3a="CAVTWO",
                    survivor=1,
                    neighbor_count=4,
                    nearest_distance=1,
                    best_similarity=0.92,
                ),
                _recurrent_viral_beta_row(
                    epitope_id="TGFBR2-4",
                    sample_id="S3",
                    cdr3b="CASSNOHIT",
                    trbv="TRBV6-5",
                    trbj="TRBJ2-7",
                ),
            ]
        )
    )

    assert list(summary.columns) == list(RECURRENT_VIRAL_BETA_GROUP_COLUMNS)
    assert len(summary) == 2

    grouped = summary.loc[summary["epitope_id"].eq("RNF43-3")].iloc[0]
    assert grouped["sample_count"] == 2
    assert grouped["unique_cdr3a_count"] == 2
    assert grouped["recurrent_row_count"] == 2
    assert grouped["survivor_blood_count"] == 5
    assert grouped["viral_neighbor_count"] == 4
    assert bool(grouped["has_viral_neighbor"])
    assert bool(grouped["has_exact_viral_cdr3b_reuse"])
    assert grouped["nearest_cdr3b_edit_distance"] == 0
    assert grouped["best_cdr3b_edit_similarity"] == 1.0
    assert grouped["best_viral_antigen_species"] == "YFV"


def test_build_recurrent_viral_beta_group_summary_returns_empty_schema() -> None:
    groups = build_recurrent_viral_beta_group_summary(pd.DataFrame())

    assert groups.empty
    assert list(groups.columns) == list(RECURRENT_VIRAL_BETA_GROUP_COLUMNS)


def test_build_recurrent_viral_target_summary_counts_best_targets() -> None:
    summary = build_recurrent_viral_target_summary(
        pd.DataFrame(
            [
                _recurrent_viral_beta_row(
                    sample_id="S1",
                    survivor=1,
                    neighbor_count=3,
                    nearest_distance=0,
                    best_similarity=1.0,
                    has_exact=True,
                    viral_species="YFV",
                    viral_epitope="LLWNGPMAV",
                ),
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    previvor=1,
                    neighbor_count=2,
                    nearest_distance=1,
                    best_similarity=0.92,
                    viral_species="YFV",
                    viral_epitope="LLWNGPMAV",
                ),
                _recurrent_viral_beta_row(
                    epitope_id="TGFBR2-4",
                    sample_id="S3",
                    neighbor_count=1,
                    best_similarity=0.8,
                    viral_species="CMV",
                    viral_epitope="TPRVTGGGAM",
                ),
                _recurrent_viral_beta_row(
                    epitope_id="TGFBR2-4",
                    sample_id="S4",
                ),
            ]
        )
    )

    assert list(summary.columns) == list(RECURRENT_VIRAL_TARGET_COLUMNS)
    assert len(summary) == 2

    yfv = summary.loc[summary["viral_antigen_species"].eq("YFV")].iloc[0]
    assert yfv["ls_epitope"] == "RNF43-3"
    assert yfv["beta_group_count"] == 2
    assert yfv["sample_count_sum"] == 2
    assert yfv["exact_beta_group_count"] == 1
    assert yfv["blood_beta_group_count"] == 2
    assert yfv["min_cdr3b_edit_distance"] == 0
    assert yfv["median_best_cdr3b_edit_similarity"] == 0.96


def test_build_recurrent_viral_target_summary_returns_empty_schema() -> None:
    summary = build_recurrent_viral_target_summary(pd.DataFrame())

    assert summary.empty
    assert list(summary.columns) == list(RECURRENT_VIRAL_TARGET_COLUMNS)


def test_build_recurrent_viral_species_sensitivity_relabels_after_holdout() -> None:
    sensitivity = build_recurrent_viral_species_sensitivity(
        recurrent_viral_clinical_summary=pd.DataFrame(
            [
                _recurrent_viral_beta_row(
                    sample_id="S1",
                    cdr3b="CASSA",
                    survivor=1,
                    neighbor_count=2,
                    nearest_distance=0,
                    best_similarity=1.0,
                    has_exact=True,
                    viral_species="CMV",
                    viral_epitope="NLVPMVATV",
                ),
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    cdr3b="CASSB",
                    neighbor_count=1,
                    nearest_distance=0,
                    best_similarity=1.0,
                    has_exact=True,
                    viral_species="CMV",
                    viral_epitope="NLVPMVATV",
                ),
            ]
        ),
        recurrent_viral_neighbors=pd.DataFrame(
            [
                _recurrent_viral_neighbor_row(
                    ls_recurrent_id="S1:RNF43-3:CASSA",
                    neighbor_rank=1,
                    cdr3b="CASSA",
                    species="CMV",
                    epitope="NLVPMVATV",
                    cdr3b_match=True,
                ),
                _recurrent_viral_neighbor_row(
                    ls_recurrent_id="S1:RNF43-3:CASSA",
                    neighbor_rank=2,
                    cdr3b="CASSA",
                    species="YFV",
                    epitope="LLWNGPMAV",
                    cdr3b_edit_distance=1,
                ),
                _recurrent_viral_neighbor_row(
                    ls_recurrent_id="S2:RNF43-3:CASSB",
                    neighbor_rank=1,
                    cdr3b="CASSB",
                    species="CMV",
                    epitope="NLVPMVATV",
                    cdr3b_match=True,
                ),
            ]
        ),
        withheld_species=("CMV",),
        permutation_count=25,
    )

    assert list(sensitivity.columns) == list(
        RECURRENT_VIRAL_SPECIES_SENSITIVITY_COLUMNS
    )

    any_blood = sensitivity.loc[sensitivity["feature_id"].eq("any_blood")]
    baseline = any_blood.loc[any_blood["withheld_species"].eq("none")].iloc[0]
    without_cmv = any_blood.loc[any_blood["withheld_species"].eq("CMV")].iloc[0]

    assert baseline["viral_neighbor_total"] == 2
    assert without_cmv["viral_neighbor_total"] == 1
    assert without_cmv["lost_viral_neighbor_beta_groups"] == 1
    assert without_cmv["observed_positive"] == 1
    assert without_cmv["exact_beta_group_total"] == 0


def test_build_recurrent_viral_species_sensitivity_returns_empty_schema() -> None:
    sensitivity = build_recurrent_viral_species_sensitivity(
        pd.DataFrame(),
        pd.DataFrame(),
    )

    assert sensitivity.empty
    assert list(sensitivity.columns) == list(
        RECURRENT_VIRAL_SPECIES_SENSITIVITY_COLUMNS
    )


def test_build_recurrent_viral_epitope_sensitivity_retests_after_holdout() -> None:
    sensitivity = build_recurrent_viral_epitope_sensitivity(
        beta_group_summary=pd.DataFrame(
            [
                _recurrent_viral_beta_row(
                    epitope_id="RNF43-3",
                    cdr3b="CASSA",
                    survivor=1,
                    neighbor_count=2,
                    nearest_distance=0,
                    best_similarity=1.0,
                    has_exact=True,
                ),
                _recurrent_viral_beta_row(
                    epitope_id="TGFBR2-4",
                    cdr3b="CASSB",
                    previvor=1,
                    neighbor_count=1,
                    nearest_distance=1,
                    best_similarity=0.9,
                ),
                _recurrent_viral_beta_row(
                    epitope_id="MSH3",
                    cdr3b="CASSC",
                ),
            ]
        ),
        withheld_epitopes=("RNF43-3",),
        permutation_count=25,
    )

    assert list(sensitivity.columns) == list(
        RECURRENT_VIRAL_EPITOPE_SENSITIVITY_COLUMNS
    )

    any_blood = sensitivity.loc[sensitivity["feature_id"].eq("any_blood")]
    baseline = any_blood.loc[any_blood["withheld_epitope"].eq("none")].iloc[0]
    without_rnf43 = any_blood.loc[
        any_blood["withheld_epitope"].eq("RNF43-3")
    ].iloc[0]

    assert baseline["viral_neighbor_total"] == 2
    assert without_rnf43["beta_group_total"] == 2
    assert without_rnf43["viral_neighbor_total"] == 1
    assert without_rnf43["lost_viral_neighbor_beta_groups"] == 1
    assert without_rnf43["observed_positive"] == 1
    assert without_rnf43["exact_beta_group_total"] == 0


def test_build_recurrent_viral_epitope_sensitivity_returns_empty_schema() -> None:
    sensitivity = build_recurrent_viral_epitope_sensitivity(pd.DataFrame())

    assert sensitivity.empty
    assert list(sensitivity.columns) == list(
        RECURRENT_VIRAL_EPITOPE_SENSITIVITY_COLUMNS
    )


def test_build_recurrent_viral_sample_sensitivity_retests_after_holdout() -> None:
    sensitivity = build_recurrent_viral_sample_sensitivity(
        pd.DataFrame(
            [
                _recurrent_viral_beta_row(
                    sample_id="S1",
                    survivor=1,
                    neighbor_count=1,
                ),
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    cdr3b="CASSIRSSYEQFF",
                    neighbor_count=1,
                ),
                _recurrent_viral_beta_row(
                    sample_id="S3",
                    survivor=1,
                    cdr3b="CASSIRSSYEQYV",
                    neighbor_count=0,
                ),
            ]
        ),
        withheld_samples=("S1",),
        permutation_count=5,
        random_state=1,
    )

    withheld = sensitivity.loc[
        sensitivity["withheld_sample_id"].eq("S1")
        & sensitivity["feature_id"].eq("any_blood")
    ].iloc[0]

    assert list(sensitivity.columns) == list(
        RECURRENT_VIRAL_SAMPLE_SENSITIVITY_COLUMNS
    )
    assert withheld["viral_neighbor_total"] == 1
    assert withheld["observed_positive"] == 0
    assert withheld["retained_sample_count"] == 2
    assert withheld["lost_viral_neighbor_beta_groups"] == 1


def test_build_recurrent_viral_sample_sensitivity_limits_ranked_holdouts() -> None:
    sensitivity = build_recurrent_viral_sample_sensitivity(
        pd.DataFrame(
            [
                _recurrent_viral_beta_row(sample_id="S1", neighbor_count=1),
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    cdr3b="CASSIRSSYEQFF",
                    neighbor_count=1,
                ),
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    cdr3b="CASSIRSSYEQYV",
                    neighbor_count=1,
                ),
            ]
        ),
        max_withheld_samples=1,
        permutation_count=5,
        random_state=1,
    )

    assert sensitivity.loc[
        sensitivity["feature_id"].eq("any_blood"),
        "withheld_sample_id",
    ].tolist() == ["none", "S2"]


def test_build_recurrent_viral_sample_sensitivity_returns_empty_schema() -> None:
    sensitivity = build_recurrent_viral_sample_sensitivity(pd.DataFrame())

    assert list(sensitivity.columns) == list(
        RECURRENT_VIRAL_SAMPLE_SENSITIVITY_COLUMNS
    )


def test_build_recurrent_viral_target_sensitivity_relabels_after_holdout() -> None:
    sensitivity = build_recurrent_viral_target_sensitivity(
        recurrent_viral_clinical_summary=pd.DataFrame(
            [
                _recurrent_viral_beta_row(
                    sample_id="S1",
                    cdr3b="CASSIRSSYEQYF",
                    survivor=1,
                    neighbor_count=1,
                ),
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    cdr3b="CASSIRSSYEQFF",
                    previvor=1,
                    neighbor_count=1,
                    viral_species="CMV",
                    viral_epitope="NLVPMVATV",
                ),
            ]
        ),
        recurrent_viral_neighbors=pd.DataFrame(
            [
                _recurrent_viral_neighbor_row(
                    "S1:RNF43-3:CASSIRSSYEQYF",
                    1,
                    "CASSIRSSYEQYF",
                    "YFV",
                    "LLWNGPMAV",
                    cdr3b_match=True,
                ),
                _recurrent_viral_neighbor_row(
                    "S2:RNF43-3:CASSIRSSYEQFF",
                    1,
                    "CASSIRSSYEQFF",
                    "CMV",
                    "NLVPMVATV",
                    cdr3b_match=True,
                ),
            ]
        ),
        withheld_targets=("YFV LLWNGPMAV",),
        permutation_count=5,
    )

    any_blood = sensitivity.loc[sensitivity["feature_id"].eq("any_blood")]

    assert list(sensitivity.columns) == list(
        RECURRENT_VIRAL_TARGET_SENSITIVITY_COLUMNS
    )
    assert any_blood["withheld_viral_target"].tolist() == ["none", "YFV LLWNGPMAV"]
    assert any_blood["retained_viral_target_count"].tolist() == [2, 1]
    assert any_blood["viral_neighbor_total"].tolist() == [2, 1]
    assert any_blood["lost_viral_neighbor_beta_groups"].tolist() == [0, 1]


def test_build_recurrent_viral_target_sensitivity_returns_empty_schema() -> None:
    sensitivity = build_recurrent_viral_target_sensitivity(
        recurrent_viral_clinical_summary=pd.DataFrame(),
        recurrent_viral_neighbors=pd.DataFrame(),
    )

    assert list(sensitivity.columns) == list(
        RECURRENT_VIRAL_TARGET_SENSITIVITY_COLUMNS
    )


def test_build_recurrent_viral_vdjdb_sensitivity_relabels_after_cutoff() -> None:
    sensitivity = build_recurrent_viral_vdjdb_sensitivity(
        recurrent_viral_clinical_summary=pd.DataFrame(
            [
                _recurrent_viral_beta_row(
                    sample_id="S1",
                    cdr3b="CASSIRSSYEQYF",
                    survivor=1,
                    neighbor_count=1,
                ),
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    cdr3b="CASSIRSSYEQFF",
                    previvor=1,
                    neighbor_count=1,
                ),
            ]
        ),
        recurrent_viral_neighbors=pd.DataFrame(
            [
                _recurrent_viral_neighbor_row(
                    "S1:RNF43-3:CASSIRSSYEQYF",
                    1,
                    "CASSIRSSYEQYF",
                    "YFV",
                    "LLWNGPMAV",
                    cdr3b_match=True,
                    vdjdb_score=0,
                ),
                _recurrent_viral_neighbor_row(
                    "S2:RNF43-3:CASSIRSSYEQFF",
                    1,
                    "CASSIRSSYEQFF",
                    "CMV",
                    "NLVPMVATV",
                    cdr3b_match=True,
                    vdjdb_score=1,
                ),
            ]
        ),
        min_vdjdb_scores=(0, 1),
        permutation_count=5,
    )

    any_blood = sensitivity.loc[sensitivity["feature_id"].eq("any_blood")]

    assert list(sensitivity.columns) == list(RECURRENT_VIRAL_VDJDB_SENSITIVITY_COLUMNS)
    assert any_blood["min_vdjdb_score"].tolist() == [0, 1]
    assert any_blood["retained_neighbor_count"].tolist() == [2, 1]
    assert any_blood["viral_neighbor_total"].tolist() == [2, 1]
    assert any_blood["lost_viral_neighbor_beta_groups"].tolist() == [0, 1]


def test_build_recurrent_viral_vdjdb_sensitivity_returns_empty_schema() -> None:
    sensitivity = build_recurrent_viral_vdjdb_sensitivity(
        recurrent_viral_clinical_summary=pd.DataFrame(),
        recurrent_viral_neighbors=pd.DataFrame(),
    )

    assert list(sensitivity.columns) == list(RECURRENT_VIRAL_VDJDB_SENSITIVITY_COLUMNS)


def test_build_recurrent_viral_sample_burden_collapses_sample_rows() -> None:
    burden = build_recurrent_viral_sample_burden(
        pd.DataFrame(
            [
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    cdr3b="CASSA",
                    survivor=1,
                    neighbor_count=1,
                    has_exact=True,
                    viral_species="CMV",
                ),
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    cdr3a="CAVTWO",
                    cdr3b="CASSA",
                    survivor=1,
                    neighbor_count=1,
                    has_exact=True,
                    viral_species="YFV",
                ),
                _recurrent_viral_beta_row(
                    sample_id="S2",
                    cdr3b="CASSB",
                    neighbor_count=0,
                ),
                _recurrent_viral_beta_row(
                    sample_id="S1",
                    cdr3b="CASSC",
                    previvor=1,
                    neighbor_count=1,
                ),
            ]
        )
    )

    assert list(burden.columns) == list(RECURRENT_VIRAL_SAMPLE_BURDEN_COLUMNS)
    assert burden["sample_id"].tolist() == ["S1", "S2"]

    s2 = burden.loc[burden["sample_id"].eq("S2")].iloc[0]
    assert s2["table_s5_row_total"] == 3
    assert s2["beta_group_total"] == 2
    assert s2["viral_neighbor_beta_group_total"] == 1
    assert s2["non_viral_beta_group_total"] == 1
    assert s2["viral_neighbor_fraction"] == 0.5
    assert s2["exact_beta_group_total"] == 1
    assert s2["survivor_blood_beta_group_count"] == 1


def test_build_recurrent_viral_sample_burden_returns_empty_schema() -> None:
    burden = build_recurrent_viral_sample_burden(pd.DataFrame())

    assert list(burden.columns) == list(RECURRENT_VIRAL_SAMPLE_BURDEN_COLUMNS)


def test_build_recurrent_viral_feature_support_flags_sparse_features() -> None:
    beta_groups = pd.DataFrame(
        [
            _recurrent_viral_beta_row(survivor=1, neighbor_count=1),
            _recurrent_viral_beta_row(
                cdr3b="CASSIRSSYEQFF",
                neighbor_count=1,
            ),
        ]
    )
    support = build_recurrent_viral_feature_support(
        row_summary=_recurrent_viral_null_summary(),
        row_null=build_recurrent_viral_stratified_null(
            _recurrent_viral_null_summary(),
            permutation_count=5,
        ),
        beta_group_summary=beta_groups,
        beta_group_null=build_recurrent_viral_stratified_null(
            beta_groups,
            permutation_count=5,
        ),
        min_feature_positive=2,
        min_viral_positive=2,
    )

    assert list(support.columns) == list(RECURRENT_VIRAL_FEATURE_SUPPORT_COLUMNS)
    assert support["table_level"].tolist()[:2] == [
        "table_s5_rows",
        "table_s5_rows",
    ]
    assert "low_support" in set(support["support_status"])


def test_build_recurrent_viral_feature_support_returns_empty_schema() -> None:
    support = build_recurrent_viral_feature_support(
        row_summary=pd.DataFrame(),
        row_null=pd.DataFrame(),
        beta_group_summary=pd.DataFrame(),
        beta_group_null=pd.DataFrame(),
    )

    assert list(support.columns) == list(RECURRENT_VIRAL_FEATURE_SUPPORT_COLUMNS)


def test_build_recurrent_viral_endpoint_readiness_lists_current_and_missing() -> None:
    readiness = build_recurrent_viral_endpoint_readiness(
        sample_burden=pd.DataFrame({"sample_id": ["P5", "S2"]}),
        feature_support=pd.DataFrame(
            [
                _recurrent_feature_support_row(
                    feature_id="any_blood",
                    feature_label="Any blood",
                    support_status="ok",
                ),
                _recurrent_feature_support_row(
                    feature_id="dual_reactive",
                    feature_label="Dual-reactive",
                    viral_neighbor_positive=1,
                    support_status="low_support",
                ),
            ]
        ),
    )

    assert list(readiness.columns) == list(RECURRENT_VIRAL_ENDPOINT_READINESS_COLUMNS)
    assert readiness["endpoint_id"].tolist() == [
        "source_any_blood",
        "dual_reactive_annotation",
        "future_crc_incidence",
        "relapse_free_survival",
        "viral_exposure_history",
    ]

    any_blood = readiness.set_index("endpoint_id").loc["source_any_blood"]
    assert any_blood["available_sample_total"] == 2
    assert any_blood["viral_neighbor_positive"] == 5
    assert any_blood["endpoint_status"] == "source_annotation_supported"

    future_crc = readiness.set_index("endpoint_id").loc["future_crc_incidence"]
    assert future_crc["support_status"] == "missing"
    assert future_crc["endpoint_status"] == "missing_outcome_data"


def test_build_recurrent_viral_endpoint_readiness_returns_empty_schema() -> None:
    readiness = build_recurrent_viral_endpoint_readiness(
        sample_burden=pd.DataFrame(),
        feature_support=pd.DataFrame(),
    )

    assert list(readiness.columns) == list(RECURRENT_VIRAL_ENDPOINT_READINESS_COLUMNS)


def _candidate_shortlist() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _candidate(
                "ls_viral_candidate:exact",
                "duzagac_2026:RNF43-3_C5",
                "RNF43-3",
                "YFV",
                "LLWNGPMAV",
                exact_cdr3b_reuse=True,
                same_trbv=True,
            ),
            _candidate(
                "ls_viral_candidate:near",
                "duzagac_2026:TGFBR2-4_C2",
                "TGFBR2-4",
                "EBV",
                "RPPIFIRRL",
                best_cdr3b_edit_distance=2,
                best_cdr3b_edit_similarity=0.88,
            ),
        ]
    )


def _candidate(
    candidate_id: str,
    clone_id: str,
    epitope: str,
    viral_species: str,
    viral_epitope: str,
    best_cdr3b_edit_distance: int = 0,
    best_cdr3b_edit_similarity: float = 1.0,
    exact_cdr3b_reuse: bool = False,
    same_trbv: bool = False,
) -> dict[str, object]:
    return {
        "candidate_id": candidate_id,
        "candidate_tier": "medium",
        "triage_score": 7,
        "ls_clone_id": clone_id,
        "ls_epitope": epitope,
        "ls_hla": "HLA-A*02:01",
        "viral_antigen_species": viral_species,
        "viral_epitope": viral_epitope,
        "viral_hla": "HLA-A*02:01",
        "best_cdr3b_edit_distance": best_cdr3b_edit_distance,
        "best_cdr3b_edit_similarity": best_cdr3b_edit_similarity,
        "same_trbv": same_trbv,
        "same_trbj": True,
        "exact_cdr3b_reuse": exact_cdr3b_reuse,
        "structure_ready": True,
    }


def _pair_geometry() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "selection_rank": 1,
                "candidate_id": "ls_viral_candidate:exact",
                "peptide_ca_rmsd": 0.89,
                "cdr3a_centroid_distance": 1.4,
                "cdr3b_centroid_distance": 2.8,
            }
        ]
    )


def _contact_overlap() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "candidate_id": "ls_viral_candidate:exact",
                "cdr3b_peptide_position_jaccard": 0.2,
                "any_cdr3_peptide_position_jaccard": 0.6,
            }
        ]
    )


def _cross_dock_contact_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _cross_dock(
                "ls_tcr_on_viral_pmhc",
                iptm=0.96,
                peptide_rmsd=0.24,
                cdr3b_distance=2.97,
                jaccard=0.6,
            ),
            _cross_dock(
                "viral_tcr_on_ls_pmhc",
                iptm=0.94,
                peptide_rmsd=0.31,
                cdr3b_distance=0.58,
                jaccard=0.8,
            ),
        ]
    )


def _cross_dock(
    structure_context: str,
    iptm: float,
    peptide_rmsd: float,
    cdr3b_distance: float,
    jaccard: float,
) -> dict[str, object]:
    return {
        "candidate_id": "ls_viral_candidate:exact",
        "structure_context": structure_context,
        "iptm": iptm,
        "peptide_ca_rmsd_to_native_target": peptide_rmsd,
        "cdr3b_centroid_distance_to_native_source": cdr3b_distance,
        "cdr3b_peptide_position_jaccard_to_native_source": jaccard,
    }


def _boltz_decoy_null() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "candidate_id": "ls_viral_candidate:exact",
                "decoy_kind": "ls_tcr_on_decoy_viral_pmhc",
                "observed_cross_dock_completed": True,
                "completed_decoy_count": 2,
                "iptm_decoys_ge_observed": 0,
                "observed_iptm": 0.96,
                "decoy_iptm_median": 0.93,
                "decoy_iptm_max": 0.95,
                "observed_iptm_minus_decoy_median": 0.03,
                "observed_cdr3b_peptide_position_jaccard_to_native_source": 0.2,
            },
            {
                "candidate_id": "ls_viral_candidate:exact",
                "decoy_kind": "viral_tcr_on_decoy_ls_pmhc",
                "observed_cross_dock_completed": True,
                "completed_decoy_count": 1,
                "iptm_decoys_ge_observed": 1,
                "observed_iptm": 0.94,
                "decoy_iptm_median": 0.96,
                "decoy_iptm_max": 0.95,
                "observed_iptm_minus_decoy_median": -0.02,
                "observed_cdr3b_peptide_position_jaccard_to_native_source": 0.8,
            },
            {
                "candidate_id": "ls_viral_candidate:near",
                "decoy_kind": "viral_tcr_on_decoy_ls_pmhc",
                "observed_cross_dock_completed": False,
                "completed_decoy_count": 1,
                "iptm_decoys_ge_observed": 0,
                "observed_iptm": "",
                "decoy_iptm_median": 0.90,
                "decoy_iptm_max": 0.91,
                "observed_iptm_minus_decoy_median": "",
                "observed_cdr3b_peptide_position_jaccard_to_native_source": "",
            },
        ]
    )


def _validated_tcrs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _validated_tcr(
                "RNF43-3 C5",
                "RNF43-3",
                "C5",
                survivor_blood_count=3,
                previvor_blood_count=1,
                tumor_adca_count=1,
                is_public=True,
                mmrd_crc_associated=True,
            ),
            _validated_tcr(
                "TGFBR2-4 C2",
                "TGFBR2-4",
                "C2",
                survivor_blood_count=1,
                premalignant_ta_count=1,
            ),
            _validated_tcr(
                "MSH3 C1",
                "MSH3",
                "C1",
                survivor_blood_count=2,
                premalignant_ta_count=4,
            ),
        ]
    )


def _validated_tcr(
    selected_tcr: str,
    epitope_id: str,
    clone_label: str,
    survivor_blood_count: int = 0,
    previvor_blood_count: int = 0,
    tumor_adca_count: int = 0,
    premalignant_ta_count: int = 0,
    is_public: bool = False,
    mmrd_crc_associated: bool = False,
) -> dict[str, object]:
    return {
        "selected_tcr": selected_tcr,
        "clone_label": clone_label,
        "epitope_id": epitope_id,
        "hla": "HLA-A*02:01",
        "survivor_blood_count": survivor_blood_count,
        "previvor_blood_count": previvor_blood_count,
        "tumor_adca_count": tumor_adca_count,
        "premalignant_ta_count": premalignant_ta_count,
        "mmrd_crc_associated": mmrd_crc_associated,
        "is_public": is_public,
        "is_dual_reactive": False,
        "expansion_category": "Medium",
    }


def _ls_epitopes() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "epitope_id": "RNF43-3",
                "hla": "HLA-A*02:01",
            },
            {
                "epitope_id": "TGFBR2-4",
                "hla": "HLA-B*07:02",
            },
        ]
    )


def _recurrent_clinical_clonotypes() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _recurrent_clinical_clonotype(
                "S1_RNF43-3_clonotype1",
                "RNF43-3",
                survivor=1,
                public=True,
                dual=True,
                expansion_category="Large",
            ),
            _recurrent_clinical_clonotype(
                "S2_TGFBR2-4_clonotype1",
                "TGFBR2-4",
                premalignant=1,
                mmrd_crc=1,
            ),
        ]
    )


def _recurrent_clinical_clonotype(
    clonotype_id: str,
    epitope_id: str,
    survivor: int = 0,
    previvor: int = 0,
    tumor: int = 0,
    premalignant: int = 0,
    mmrd_crc: int = 0,
    public: bool = False,
    dual: bool = False,
    expansion_category: str = "",
) -> dict[str, object]:
    return {
        "source_workbook": "mmc6.xlsx",
        "source_sheet": "Table S5",
        "clonotype_id": clonotype_id,
        "selected_tcr": "",
        "raw_neoag_specificity": epitope_id,
        "epitope_id": epitope_id,
        "sample_id": clonotype_id.split("_", maxsplit=1)[0],
        "trav": "TRAV12-2",
        "traj": "TRAJ42",
        "cdr3a": "CAASSSNTGKLIF",
        "trbv": "TRBV7-2",
        "trbj": "TRBJ2-7",
        "cdr3b": "CASSIRSSYEQYF",
        "survivor_blood_count": survivor,
        "previvor_blood_count": previvor,
        "tumor_adca_count": tumor,
        "premalignant_ta_count": premalignant,
        "mmrd_crc_overlap_count": mmrd_crc,
        "present_in_survivors": survivor > 0,
        "present_in_previvors": previvor > 0,
        "is_public": public,
        "is_dual_reactive": dual,
        "dual_reactive_count": int(dual),
        "frequency": 10,
        "proportion": 0.1,
        "expansion_category": expansion_category,
    }


def _recurrent_viral_null_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _recurrent_viral_null_row(
                hla="HLA-A*02:01",
                cdr3b="CASS",
                public=True,
                viral=True,
                survivor=1,
            ),
            _recurrent_viral_null_row(
                hla="HLA-A*02:01",
                cdr3b="CAST",
                public=True,
                viral=False,
            ),
            _recurrent_viral_null_row(
                hla="HLA-A*02:01",
                cdr3b="CASA",
                public=True,
                viral=True,
                previvor=1,
                dual=True,
            ),
            _recurrent_viral_null_row(
                hla="HLA-A*02:01",
                cdr3b="CASG",
                public=False,
                viral=False,
                survivor=1,
            ),
            _recurrent_viral_null_row(
                hla="HLA-B*07:02",
                cdr3b="CASSQ",
                public=False,
                viral=True,
                tumor=1,
                mmrd_crc=1,
            ),
            _recurrent_viral_null_row(
                hla="HLA-B*07:02",
                cdr3b="CASQQ",
                public=False,
                viral=False,
            ),
        ]
    )


def _recurrent_viral_null_row(
    hla: str,
    cdr3b: str,
    public: bool,
    viral: bool,
    survivor: int = 0,
    previvor: int = 0,
    tumor: int = 0,
    premalignant: int = 0,
    mmrd_crc: int = 0,
    dual: bool = False,
) -> dict[str, object]:
    return {
        "hla": hla,
        "cdr3b": cdr3b,
        "survivor_blood_count": survivor,
        "previvor_blood_count": previvor,
        "tumor_adca_count": tumor,
        "premalignant_ta_count": premalignant,
        "mmrd_crc_overlap_count": mmrd_crc,
        "is_public": public,
        "is_dual_reactive": dual,
        "dual_reactive_count": int(dual),
        "expansion_category": "",
        "has_viral_neighbor": viral,
    }


def _recurrent_viral_beta_row(
    epitope_id: str = "RNF43-3",
    sample_id: str = "S1",
    cdr3a: str = "CAVONE",
    cdr3b: str = "CASSIRSSYEQYF",
    trbv: str = "TRBV19",
    trbj: str = "TRBJ2-7",
    survivor: int = 0,
    previvor: int = 0,
    neighbor_count: int = 0,
    nearest_distance: object = "",
    best_similarity: object = "",
    has_exact: bool = False,
    viral_species: str = "YFV",
    viral_epitope: str = "LLWNGPMAV",
) -> dict[str, object]:
    return {
        "ls_recurrent_id": f"{sample_id}:{epitope_id}:{cdr3b}",
        "clonotype_id": f"{sample_id}_{epitope_id}",
        "epitope_id": epitope_id,
        "sample_id": sample_id,
        "hla": "HLA-A*02:01",
        "cdr3a": cdr3a,
        "trav": "TRAV1-2",
        "traj": "TRAJ33",
        "cdr3b": cdr3b,
        "trbv": trbv,
        "trbj": trbj,
        "survivor_blood_count": survivor,
        "previvor_blood_count": previvor,
        "tumor_adca_count": 0,
        "premalignant_ta_count": 0,
        "mmrd_crc_overlap_count": 0,
        "present_in_survivors": survivor > 0,
        "present_in_previvors": previvor > 0,
        "is_public": False,
        "is_dual_reactive": False,
        "dual_reactive_count": 0,
        "frequency": 10,
        "proportion": 0.1,
        "sample_count": 1,
        "expansion_category": "",
        "has_viral_neighbor": neighbor_count > 0,
        "viral_neighbor_count": neighbor_count,
        "exact_viral_cdr3b_reuse_count": int(has_exact),
        "has_exact_viral_cdr3b_reuse": has_exact,
        "unique_viral_species": int(neighbor_count > 0),
        "nearest_cdr3b_edit_distance": nearest_distance,
        "best_cdr3b_edit_similarity": best_similarity,
        "best_peptide_edit_similarity": 0.1 if neighbor_count else "",
        "best_viral_antigen_species": viral_species if neighbor_count else "",
        "best_viral_epitope": viral_epitope if neighbor_count else "",
    }


def _recurrent_viral_neighbor_row(
    ls_recurrent_id: str,
    neighbor_rank: int,
    cdr3b: str,
    species: str,
    epitope: str,
    cdr3b_match: bool = False,
    cdr3b_edit_distance: int = 0,
    vdjdb_score: int = 1,
) -> dict[str, object]:
    return {
        "neighbor_id": f"{ls_recurrent_id}:{neighbor_rank}",
        "ls_recurrent_id": ls_recurrent_id,
        "neighbor_rank": neighbor_rank,
        "ls_epitope": "RNF43-3",
        "ls_hla": "HLA-A*02:01",
        "ls_cdr3b": cdr3b,
        "ls_trbv": "TRBV19",
        "ls_trbj": "TRBJ2-7",
        "viral_source_record": f"viral:{neighbor_rank}",
        "cdr3b_match": cdr3b_match,
        "viral_antigen_species": species,
        "viral_epitope": epitope,
        "viral_vdjdb_score": vdjdb_score,
        "cdr3b_edit_distance": cdr3b_edit_distance,
        "cdr3b_edit_similarity": 1 - cdr3b_edit_distance / 10,
        "peptide_edit_similarity": 0.1,
    }


def _recurrent_feature_support_row(
    feature_id: str,
    feature_label: str,
    viral_neighbor_positive: int = 5,
    support_status: str = "ok",
) -> dict[str, object]:
    return {
        "table_level": "beta_groups",
        "feature_id": feature_id,
        "feature_label": feature_label,
        "entry_total": 20,
        "feature_positive_total": 7,
        "viral_neighbor_total": 10,
        "viral_neighbor_positive": viral_neighbor_positive,
        "feature_positive_fraction": 0.35,
        "viral_neighbor_fraction": viral_neighbor_positive / 10,
        "null_median_positive": 3,
        "null_p05_positive": 1,
        "null_p95_positive": 6,
        "empirical_p_ge": 0.1,
        "support_status": support_status,
    }


def _source_counts(
    clone_id: str,
    survivor: int = 0,
    previvor: int = 0,
    tumor: int = 0,
    premalignant: int = 0,
) -> dict[str, object]:
    return {
        "clonotype_id": clone_id,
        "survivor_blood_count": survivor,
        "previvor_blood_count": previvor,
        "tumor_adca_count": tumor,
        "premalignant_ta_count": premalignant,
    }


def _clinical_source_clone(
    clone_id: str,
    survivor: int = 0,
    previvor: int = 0,
    tumor: int = 0,
    premalignant: int = 0,
    exact: bool = False,
    structure_ready: bool = False,
) -> dict[str, object]:
    return {
        "ls_clone_id": clone_id,
        "has_exact_cdr3b_reuse": exact,
        "has_structure_ready_candidate": structure_ready,
        **_source_counts(clone_id, survivor, previvor, tumor, premalignant),
    }


def _structure_decoy_source_clone(
    clone_id: str,
    survivor: int = 0,
    previvor: int = 0,
    tumor: int = 0,
    premalignant: int = 0,
    observed: int = 0,
    beat_all: int = 0,
) -> dict[str, object]:
    return {
        "ls_clone_id": clone_id,
        "decoy_candidate_count": 1,
        "observed_decoy_candidate_count": observed,
        "beat_all_decoy_candidate_count": beat_all,
        **_source_counts(clone_id, survivor, previvor, tumor, premalignant),
    }
