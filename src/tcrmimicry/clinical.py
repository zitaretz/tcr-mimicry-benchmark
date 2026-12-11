"""Clinical-context joins for LS-vs-viral mimicry candidates."""

from __future__ import annotations

import hashlib
from collections.abc import Sequence

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from tcrmimicry.matches import recurrent_clonotype_row_id

CLINICAL_FIELDS = (
    "survivor_blood_count",
    "previvor_blood_count",
    "tumor_adca_count",
    "premalignant_ta_count",
    "mmrd_crc_associated",
    "is_public",
    "is_dual_reactive",
    "expansion_category",
)

CANDIDATE_CLINICAL_OVERLAP_COLUMNS = (
    "candidate_rank",
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "viral_antigen_species",
    "viral_epitope",
    "viral_hla",
    "best_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "same_trbv",
    "same_trbj",
    "exact_cdr3b_reuse",
    *CLINICAL_FIELDS,
)

CLINICAL_CLONE_SUMMARY_COLUMNS = (
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    *CLINICAL_FIELDS,
    "has_viral_candidate",
    "candidate_count",
    "best_candidate_rank",
    "best_triage_score",
    "best_candidate_tier",
    "best_viral_antigen_species",
    "best_viral_epitope",
    "best_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "exact_cdr3b_reuse_count",
    "has_exact_cdr3b_reuse",
    "has_same_trbv",
    "has_same_trbj",
    "has_structure_ready_candidate",
)

CLINICAL_GROUP_SUMMARY_COLUMNS = (
    "exact_cdr3b_reuse_status",
    "has_exact_cdr3b_reuse",
    "clone_count",
    "candidate_count_sum",
    "structure_ready_clone_count",
    "survivor_blood_count_sum",
    "previvor_blood_count_sum",
    "tumor_adca_count_sum",
    "premalignant_ta_count_sum",
    "mmrd_crc_associated_count",
    "public_count",
    "dual_reactive_count",
)

STRUCTURE_CLINICAL_NATIVE_COLUMNS = (
    "candidate_id",
    "structure_selection_rank",
    "native_pair_completed",
    "native_peptide_ca_rmsd",
    "native_cdr3a_centroid_distance",
    "native_cdr3b_centroid_distance",
    "native_cdr3b_peptide_position_jaccard",
    "native_any_cdr3_peptide_position_jaccard",
)

CROSS_DOCK_CONTEXTS = {
    "ls_tcr_on_viral_pmhc": "ls_tcr_on_viral",
    "viral_tcr_on_ls_pmhc": "viral_tcr_on_ls",
}

CROSS_DOCK_METRICS = (
    "iptm",
    "peptide_ca_rmsd_to_native_target",
    "cdr3b_centroid_distance_to_native_source",
    "cdr3b_peptide_position_jaccard_to_native_source",
)

STRUCTURE_CLINICAL_CROSS_DOCK_COLUMNS = (
    "candidate_id",
    "cross_dock_completed_count",
    *(
        f"{prefix}_{metric}"
        for prefix in CROSS_DOCK_CONTEXTS.values()
        for metric in CROSS_DOCK_METRICS
    ),
)

STRUCTURE_CLINICAL_CONTEXT_COLUMNS = (
    "candidate_rank",
    "structure_selection_rank",
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "viral_antigen_species",
    "viral_epitope",
    "viral_hla",
    "best_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "same_trbv",
    "same_trbj",
    "exact_cdr3b_reuse",
    "native_pair_completed",
    "cross_dock_completed_count",
    "native_peptide_ca_rmsd",
    "native_cdr3a_centroid_distance",
    "native_cdr3b_centroid_distance",
    "native_cdr3b_peptide_position_jaccard",
    "native_any_cdr3_peptide_position_jaccard",
    "ls_tcr_on_viral_iptm",
    "ls_tcr_on_viral_peptide_ca_rmsd_to_native_target",
    "ls_tcr_on_viral_cdr3b_centroid_distance_to_native_source",
    "ls_tcr_on_viral_cdr3b_peptide_position_jaccard_to_native_source",
    "viral_tcr_on_ls_iptm",
    "viral_tcr_on_ls_peptide_ca_rmsd_to_native_target",
    "viral_tcr_on_ls_cdr3b_centroid_distance_to_native_source",
    "viral_tcr_on_ls_cdr3b_peptide_position_jaccard_to_native_source",
    *CLINICAL_FIELDS,
)

STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS = (
    "candidate_rank",
    "structure_selection_rank",
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "viral_epitope",
    "exact_cdr3b_reuse",
    "native_pair_completed",
    "cross_dock_completed_count",
    "boltz_decoy_signal",
    "decoy_group_count",
    "completed_decoy_count",
    "observed_decoy_group_count",
    "observed_beat_all_decoy_count",
    "min_observed_iptm_minus_decoy_median",
    "min_observed_iptm_minus_decoy_max",
    *CLINICAL_FIELDS,
)

STRUCTURE_DECOY_CLONE_CLINICAL_CONTEXT_COLUMNS = (
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "survivor_blood_count",
    "previvor_blood_count",
    "tumor_adca_count",
    "premalignant_ta_count",
    "mmrd_crc_associated",
    "is_public",
    "is_dual_reactive",
    "expansion_category",
    "has_viral_candidate",
    "candidate_count",
    "best_candidate_rank",
    "best_candidate_tier",
    "best_viral_antigen_species",
    "best_viral_epitope",
    "has_exact_cdr3b_reuse",
    "has_structure_ready_candidate",
    "boltz_decoy_signal",
    "best_decoy_candidate_rank",
    "best_decoy_viral_antigen_species",
    "best_decoy_viral_epitope",
    "decoy_candidate_count",
    "observed_decoy_candidate_count",
    "beat_all_decoy_candidate_count",
    "decoys_only_candidate_count",
    "observed_decoy_group_count",
    "observed_beat_all_decoy_count",
    "completed_decoy_count",
)

STRUCTURE_DECOY_CLONE_DECISION_COLUMNS = (
    "support_rank",
    "support_call",
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "best_tested_candidate_rank",
    "best_tested_viral_antigen_species",
    "best_tested_viral_epitope",
    "tested_candidate_count",
    "observed_candidate_count",
    "supported_candidate_count",
    "total_candidate_count",
    "completed_decoy_count",
    "survivor_previvor_blood_count",
    "tumor_ta_count",
    "mmrd_crc_associated",
    "is_public",
    "is_dual_reactive",
    "has_exact_cdr3b_reuse",
)

STRUCTURE_DECOY_EVIDENCE_ATLAS_COLUMNS = (
    "evidence_rank",
    "support_call",
    "candidate_rank",
    "structure_selection_rank",
    "candidate_id",
    "boltz_batches",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "viral_epitope",
    "exact_cdr3b_reuse",
    "observed_direction_count",
    "supported_direction_count",
    "contested_direction_count",
    "completed_decoy_count",
    "ls_tcr_on_viral_iptm",
    "ls_tcr_on_viral_decoy_iptm_median",
    "ls_tcr_on_viral_iptm_margin",
    "ls_tcr_on_viral_cdr3b_jaccard",
    "viral_tcr_on_ls_iptm",
    "viral_tcr_on_ls_decoy_iptm_median",
    "viral_tcr_on_ls_iptm_margin",
    "viral_tcr_on_ls_cdr3b_jaccard",
    "best_observed_iptm_margin",
    "worst_observed_iptm_margin",
    "survivor_previvor_blood_count",
    "tumor_ta_count",
    "mmrd_crc_associated",
    "is_public",
)

DECOY_EVIDENCE_DIRECTIONS = (
    ("ls_tcr_on_decoy_viral_pmhc", "ls_tcr_on_viral"),
    ("viral_tcr_on_decoy_ls_pmhc", "viral_tcr_on_ls"),
)

DECOY_CLONE_SUPPORT_CALLS = {
    "all_observed_beat_decoys": "observed_beats_decoys",
    "some_observed_decoy_ge": "observed_contested",
    "decoys_only": "decoys_only",
    "not_tested": "not_tested",
}

DECOY_CLONE_SUPPORT_ORDER = {
    "observed_beats_decoys": 0,
    "observed_contested": 1,
    "decoys_only": 2,
    "not_tested": 3,
}

DECOY_CLONE_COUNT_COLUMNS = (
    "decoy_candidate_count",
    "observed_decoy_candidate_count",
    "beat_all_decoy_candidate_count",
    "decoys_only_candidate_count",
    "observed_decoy_group_count",
    "observed_beat_all_decoy_count",
    "completed_decoy_count",
)

DECOY_SIGNAL_ORDER = {
    "all_observed_beat_decoys": 0,
    "some_observed_decoy_ge": 1,
    "decoys_only": 2,
    "not_tested": 3,
}

CLINICAL_SOURCE_ENRICHMENT_COLUMNS = (
    "group_id",
    "group_label",
    "clone_count",
    "survivor_blood_count_sum",
    "previvor_blood_count_sum",
    "blood_count_sum",
    "tumor_adca_count_sum",
    "premalignant_ta_count_sum",
    "tissue_count_sum",
    "total_overlap_count",
    "blood_fraction",
    "recurrent_background_blood_fraction",
    "odds_ratio_vs_recurrent",
    "fisher_p_vs_recurrent",
)

RECURRENT_VIRAL_CLINICAL_COLUMNS = (
    "ls_recurrent_id",
    "clonotype_id",
    "epitope_id",
    "sample_id",
    "hla",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "survivor_blood_count",
    "previvor_blood_count",
    "tumor_adca_count",
    "premalignant_ta_count",
    "mmrd_crc_overlap_count",
    "present_in_survivors",
    "present_in_previvors",
    "is_public",
    "is_dual_reactive",
    "dual_reactive_count",
    "frequency",
    "proportion",
    "expansion_category",
    "has_viral_neighbor",
    "viral_neighbor_count",
    "exact_viral_cdr3b_reuse_count",
    "has_exact_viral_cdr3b_reuse",
    "unique_viral_species",
    "nearest_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "best_peptide_edit_similarity",
    "best_viral_antigen_species",
    "best_viral_epitope",
)

RECURRENT_VIRAL_BETA_GROUP_COLUMNS = (
    "beta_group_id",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "representative_cdr3a",
    "representative_trav",
    "representative_traj",
    "recurrent_row_count",
    "sample_count",
    "unique_cdr3a_count",
    "survivor_blood_count",
    "previvor_blood_count",
    "tumor_adca_count",
    "premalignant_ta_count",
    "mmrd_crc_overlap_count",
    "present_in_survivors",
    "present_in_previvors",
    "is_public",
    "is_dual_reactive",
    "dual_reactive_count",
    "frequency",
    "proportion",
    "expansion_category",
    "has_viral_neighbor",
    "viral_neighbor_count",
    "exact_viral_cdr3b_reuse_count",
    "has_exact_viral_cdr3b_reuse",
    "unique_viral_species",
    "nearest_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "best_peptide_edit_similarity",
    "best_viral_antigen_species",
    "best_viral_epitope",
)

RECURRENT_VIRAL_TARGET_COLUMNS = (
    "viral_target_id",
    "viral_antigen_species",
    "viral_epitope",
    "ls_epitope",
    "beta_group_count",
    "sample_count_sum",
    "exact_beta_group_count",
    "blood_beta_group_count",
    "survivor_blood_beta_group_count",
    "previvor_blood_beta_group_count",
    "tumor_or_ta_beta_group_count",
    "mmrd_crc_beta_group_count",
    "public_beta_group_count",
    "dual_reactive_beta_group_count",
    "min_cdr3b_edit_distance",
    "median_best_cdr3b_edit_similarity",
    "median_best_peptide_edit_similarity",
)

RECURRENT_VIRAL_FEATURE_ENRICHMENT_COLUMNS = (
    "feature_id",
    "feature_label",
    "viral_neighbor_positive",
    "viral_neighbor_total",
    "viral_neighbor_fraction",
    "non_neighbor_positive",
    "non_neighbor_total",
    "non_neighbor_fraction",
    "odds_ratio",
    "fisher_p",
)

RECURRENT_VIRAL_FEATURES = (
    ("survivor_blood", "Survivor blood"),
    ("previvor_blood", "Previvor blood"),
    ("any_blood", "Any blood"),
    ("adca_or_ta", "Tumor or TA"),
    ("mmrd_crc", "MMRd CRC overlap"),
    ("public", "Public clonotype"),
    ("dual_reactive", "Dual-reactive"),
    ("expanded", "Expanded"),
)

RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS = (
    "feature_id",
    "feature_label",
    "observed_positive",
    "viral_neighbor_total",
    "observed_fraction",
    "null_mean_positive",
    "null_median_positive",
    "null_p05_positive",
    "null_p95_positive",
    "null_median_fraction",
    "empirical_p_ge",
    "stratum_count",
    "variable_stratum_count",
    "permutation_count",
)

RECURRENT_VIRAL_SPECIES_SENSITIVITY_COLUMNS = (
    "withheld_species",
    "retained_species_count",
    "lost_viral_neighbor_beta_groups",
    "beta_group_total",
    "exact_beta_group_total",
    *RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS,
)

RECURRENT_VIRAL_EPITOPE_SENSITIVITY_COLUMNS = (
    "withheld_epitope",
    "retained_epitope_count",
    "lost_viral_neighbor_beta_groups",
    "beta_group_total",
    "exact_beta_group_total",
    *RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS,
)

RECURRENT_VIRAL_TARGET_SENSITIVITY_COLUMNS = (
    "withheld_viral_target",
    "retained_viral_target_count",
    "lost_viral_neighbor_beta_groups",
    "beta_group_total",
    "exact_beta_group_total",
    *RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS,
)

RECURRENT_VIRAL_SAMPLE_SENSITIVITY_COLUMNS = (
    "withheld_sample_id",
    "retained_sample_count",
    "lost_viral_neighbor_beta_groups",
    "beta_group_total",
    "exact_beta_group_total",
    *RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS,
)

RECURRENT_VIRAL_VDJDB_SENSITIVITY_COLUMNS = (
    "min_vdjdb_score",
    "retained_neighbor_count",
    "lost_viral_neighbor_beta_groups",
    "beta_group_total",
    "exact_beta_group_total",
    *RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS,
)

RECURRENT_VIRAL_SAMPLE_BURDEN_COLUMNS = (
    "sample_id",
    "table_s5_row_total",
    "beta_group_total",
    "viral_neighbor_beta_group_total",
    "non_viral_beta_group_total",
    "viral_neighbor_fraction",
    "exact_beta_group_total",
    "unique_ls_epitope_total",
    "unique_viral_species_total",
    "top_ls_epitope",
    "top_ls_epitope_beta_group_count",
    "top_viral_species",
    "top_viral_species_beta_group_count",
    "survivor_blood_beta_group_count",
    "previvor_blood_beta_group_count",
    "tumor_or_ta_beta_group_count",
    "mmrd_crc_beta_group_count",
)

RECURRENT_VIRAL_FEATURE_SUPPORT_COLUMNS = (
    "table_level",
    "feature_id",
    "feature_label",
    "entry_total",
    "feature_positive_total",
    "viral_neighbor_total",
    "viral_neighbor_positive",
    "feature_positive_fraction",
    "viral_neighbor_fraction",
    "null_median_positive",
    "null_p05_positive",
    "null_p95_positive",
    "empirical_p_ge",
    "support_status",
)

RECURRENT_VIRAL_ENDPOINT_READINESS_COLUMNS = (
    "endpoint_id",
    "endpoint_label",
    "clinical_question",
    "analysis_unit",
    "available_sample_total",
    "entry_total",
    "feature_positive_total",
    "viral_neighbor_total",
    "viral_neighbor_positive",
    "support_status",
    "endpoint_status",
    "current_readout",
    "needed_next",
)

RECURRENT_VIRAL_STRATIFIED_NULL_FEATURES = tuple(
    feature
    for feature in RECURRENT_VIRAL_FEATURES
    if feature[0] not in {"public", "expanded"}
)

RECURRENT_VIRAL_ENDPOINT_FEATURES = (
    (
        "any_blood",
        "source_any_blood",
        "Any blood source annotation",
        "Do exact/near viral-neighbor beta groups concentrate in blood-derived LS TCRs?",
        "Pair donor-level TCR repertoires with follow-up and CRC incidence.",
    ),
    (
        "survivor_blood",
        "source_survivor_blood",
        "Survivor blood source annotation",
        "Do exact/near viral-neighbor beta groups concentrate in survivor blood?",
        "Separate survivor sampling from post-cancer treatment and survival effects.",
    ),
    (
        "previvor_blood",
        "source_previvor_blood",
        "Previvor blood source annotation",
        "Do exact/near viral-neighbor beta groups concentrate in previvor blood?",
        "Add longitudinal unaffected LS carriers with person-time and CRC outcomes.",
    ),
    (
        "adca_or_ta",
        "source_tumor_or_ta",
        "Tumor or TA source annotation",
        "Do exact/near viral-neighbor beta groups concentrate in tumors or adenomas?",
        "Add enough tumor and adenoma TCRs to support a source-stratified null.",
    ),
    (
        "mmrd_crc",
        "mmrd_crc_overlap",
        "MMRd CRC overlap annotation",
        "Do exact/near viral-neighbor beta groups overlap MMRd CRC-associated TCRs?",
        "Add MMRd CRC cohorts with donor-level clone counts and outcome metadata.",
    ),
    (
        "dual_reactive",
        "dual_reactive_annotation",
        "Dual-reactive LS annotation",
        "Do exact/near viral-neighbor beta groups concentrate in dual-reactive LS TCRs?",
        "Add independent functional cross-reactivity assays for each candidate TCR.",
    ),
)

RECURRENT_VIRAL_MISSING_ENDPOINTS = (
    (
        "future_crc_incidence",
        "Future CRC incidence",
        "Do carriers of viral-like LS TCRs have lower future CRC incidence?",
        "donors",
        (
            "Pair baseline blood TCR repertoires with age, HLA, surveillance, "
            "person-time, and future CRC outcomes."
        ),
    ),
    (
        "relapse_free_survival",
        "Relapse-free survival",
        "Do viral-like LS TCRs associate with relapse-free survival?",
        "donors",
        "Pair tumor or blood TCR repertoires with treatment, stage, relapse dates, and censoring.",
    ),
    (
        "viral_exposure_history",
        "Viral exposure history",
        "Are viral-like LS TCRs explained by matched viral exposure or vaccination history?",
        "donors",
        (
            "Add donor viral serology, vaccine history, infection history, or "
            "virus-specific tetramer panels."
        ),
    ),
)


def build_clinical_overlap_report(
    candidate_shortlist: pd.DataFrame,
    validated_tcrs: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Build candidate- and LS-clone-level clinical overlap tables."""
    clone_summary = build_clinical_clone_summary(validated_tcrs, candidate_shortlist)
    return {
        "candidate_clinical_overlap": build_candidate_clinical_overlap(
            candidate_shortlist,
            validated_tcrs,
        ),
        "clinical_clone_summary": clone_summary,
        "clinical_group_summary": summarize_clinical_groups(clone_summary),
    }


def build_structure_clinical_context(
    candidate_clinical_overlap: pd.DataFrame,
    pair_geometry: pd.DataFrame,
    contact_overlap: pd.DataFrame,
    cross_dock_contact_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Join clinical candidate rows to native and cross-dock structure metrics."""
    if candidate_clinical_overlap.empty:
        return pd.DataFrame(columns=STRUCTURE_CLINICAL_CONTEXT_COLUMNS)

    structure = build_structure_clinical_metrics(
        pair_geometry,
        contact_overlap,
        cross_dock_contact_summary,
    )
    context = candidate_clinical_overlap.merge(
        structure,
        on="candidate_id",
        how="left",
    )
    context["native_pair_completed"] = context["native_pair_completed"].map(_bool)
    context["cross_dock_completed_count"] = (
        context["cross_dock_completed_count"].fillna(0).astype(int)
    )
    context["structure_selection_rank"] = pd.to_numeric(
        context["structure_selection_rank"],
        errors="coerce",
    ).astype("Int64")

    structure_columns = (
        set(STRUCTURE_CLINICAL_NATIVE_COLUMNS)
        | set(STRUCTURE_CLINICAL_CROSS_DOCK_COLUMNS)
    ) - {
        "candidate_id",
        "native_pair_completed",
        "cross_dock_completed_count",
        "structure_selection_rank",
    }
    for column in structure_columns:
        context[column] = context[column].fillna("")

    return context.loc[:, STRUCTURE_CLINICAL_CONTEXT_COLUMNS]


def build_structure_decoy_clinical_context(
    structure_clinical_context: pd.DataFrame,
    boltz_decoy_null: pd.DataFrame,
) -> pd.DataFrame:
    """Join wrong-pMHC decoy-null summaries to candidate clinical context."""
    if structure_clinical_context.empty or boltz_decoy_null.empty:
        return pd.DataFrame(columns=STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS)

    decoy_summary = _summarize_boltz_decoy_null(boltz_decoy_null)
    context = structure_clinical_context.merge(
        decoy_summary,
        on="candidate_id",
        how="inner",
    )
    if context.empty:
        return pd.DataFrame(columns=STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS)

    return (
        context.loc[:, STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS]
        .sort_values("candidate_rank")
        .reset_index(drop=True)
    )


def build_unified_structure_decoy_clinical_context(
    first_batch_decoy_context: pd.DataFrame,
    candidate_clinical_overlap: pd.DataFrame,
    additional_boltz_decoy_null: pd.DataFrame,
) -> pd.DataFrame:
    """Merge first-batch and follow-up Boltz decoy evidence into one LS view."""
    if first_batch_decoy_context.empty and (
        candidate_clinical_overlap.empty or additional_boltz_decoy_null.empty
    ):
        return pd.DataFrame(columns=STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS)

    additional_context = _structure_decoy_context_from_candidate_overlap(
        candidate_clinical_overlap,
        additional_boltz_decoy_null,
    )
    context = pd.concat(
        [
            first_batch_decoy_context.reindex(
                columns=STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS
            ),
            additional_context,
        ],
        ignore_index=True,
    )

    if context.empty:
        return pd.DataFrame(columns=STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS)

    context["candidate_rank"] = pd.to_numeric(
        context["candidate_rank"],
        errors="coerce",
    )
    context["structure_selection_rank"] = pd.to_numeric(
        context["structure_selection_rank"],
        errors="coerce",
    )

    return (
        context.sort_values(["candidate_rank", "structure_selection_rank"])
        .drop_duplicates("candidate_id", keep="first")
        .loc[:, STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS]
        .reset_index(drop=True)
    )


def build_structure_decoy_clone_clinical_context(
    clinical_clone_summary: pd.DataFrame,
    structure_decoy_clinical_context: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize Boltz wrong-pMHC evidence once per LS clone."""
    if clinical_clone_summary.empty:
        return pd.DataFrame(columns=STRUCTURE_DECOY_CLONE_CLINICAL_CONTEXT_COLUMNS)

    decoy_summary = _summarize_structure_decoys_by_clone(
        structure_decoy_clinical_context,
    )
    context = clinical_clone_summary.merge(
        decoy_summary,
        on="ls_clone_id",
        how="left",
    )

    for column in DECOY_CLONE_COUNT_COLUMNS:
        context[column] = context[column].fillna(0).astype(int)

    for column in (
        "boltz_decoy_signal",
        "best_decoy_candidate_rank",
        "best_decoy_viral_antigen_species",
        "best_decoy_viral_epitope",
    ):
        context[column] = context[column].fillna("")

    context["boltz_decoy_signal"] = context["boltz_decoy_signal"].replace(
        "",
        "not_tested",
    )
    context["_decoy_signal_order"] = (
        context["boltz_decoy_signal"].map(DECOY_SIGNAL_ORDER).fillna(99)
    )
    context["_best_decoy_rank"] = pd.to_numeric(
        context["best_decoy_candidate_rank"],
        errors="coerce",
    ).fillna(999)
    context["_best_candidate_rank"] = pd.to_numeric(
        context["best_candidate_rank"],
        errors="coerce",
    ).fillna(999)

    return (
        context.sort_values(
            [
                "_decoy_signal_order",
                "_best_decoy_rank",
                "_best_candidate_rank",
                "ls_clone_id",
            ]
        )
        .loc[:, STRUCTURE_DECOY_CLONE_CLINICAL_CONTEXT_COLUMNS]
        .reset_index(drop=True)
    )


def build_structure_decoy_clone_decisions(
    structure_decoy_clone_context: pd.DataFrame,
) -> pd.DataFrame:
    """Distill clone-level Boltz decoy evidence to one support call per LS clone."""
    if structure_decoy_clone_context.empty:
        return pd.DataFrame(columns=STRUCTURE_DECOY_CLONE_DECISION_COLUMNS)

    decisions = structure_decoy_clone_context.copy()
    for column in (
        "best_decoy_candidate_rank",
        "decoy_candidate_count",
        "observed_decoy_candidate_count",
        "beat_all_decoy_candidate_count",
        "candidate_count",
        "completed_decoy_count",
        "survivor_blood_count",
        "previvor_blood_count",
        "tumor_adca_count",
        "premalignant_ta_count",
    ):
        decisions[column] = pd.to_numeric(decisions[column], errors="coerce").fillna(0)
    decisions["best_decoy_candidate_rank"] = decisions[
        "best_decoy_candidate_rank"
    ].astype(int)

    decisions["support_call"] = (
        decisions["boltz_decoy_signal"]
        .map(DECOY_CLONE_SUPPORT_CALLS)
        .fillna("not_tested")
    )
    decisions["support_rank"] = (
        decisions["support_call"].map(DECOY_CLONE_SUPPORT_ORDER).fillna(99).astype(int)
    )
    decisions["best_tested_candidate_rank"] = decisions[
        "best_decoy_candidate_rank"
    ].where(decisions["best_decoy_candidate_rank"].gt(0), "")
    decisions["best_tested_viral_antigen_species"] = decisions[
        "best_decoy_viral_antigen_species"
    ].where(decisions["best_tested_candidate_rank"].ne(""), "")
    decisions["best_tested_viral_epitope"] = decisions[
        "best_decoy_viral_epitope"
    ].where(decisions["best_tested_candidate_rank"].ne(""), "")
    decisions["survivor_previvor_blood_count"] = (
        decisions["survivor_blood_count"] + decisions["previvor_blood_count"]
    ).astype(int)
    decisions["tumor_ta_count"] = (
        decisions["tumor_adca_count"] + decisions["premalignant_ta_count"]
    ).astype(int)
    decisions = decisions.rename(
        columns={
            "decoy_candidate_count": "tested_candidate_count",
            "observed_decoy_candidate_count": "observed_candidate_count",
            "beat_all_decoy_candidate_count": "supported_candidate_count",
            "candidate_count": "total_candidate_count",
        }
    )

    return (
        decisions.sort_values(
            [
                "support_rank",
                "best_tested_candidate_rank",
                "best_candidate_rank",
                "ls_clone_id",
            ]
        )
        .loc[:, STRUCTURE_DECOY_CLONE_DECISION_COLUMNS]
        .reset_index(drop=True)
    )


def build_structure_decoy_evidence_atlas(
    structure_decoy_clinical_context: pd.DataFrame,
    boltz_decoy_null: pd.DataFrame,
) -> pd.DataFrame:
    """Rank LS/viral Boltz candidates with direction-level decoy evidence."""
    if structure_decoy_clinical_context.empty or boltz_decoy_null.empty:
        return pd.DataFrame(columns=STRUCTURE_DECOY_EVIDENCE_ATLAS_COLUMNS)

    decoys = boltz_decoy_null.copy()
    decoys["observed_cross_dock_completed"] = decoys[
        "observed_cross_dock_completed"
    ].map(_bool)
    for column in (
        "observed_iptm",
        "decoy_iptm_median",
        "observed_iptm_minus_decoy_median",
        "observed_cdr3b_peptide_position_jaccard_to_native_source",
        "iptm_decoys_ge_observed",
        "completed_decoy_count",
    ):
        decoys[column] = pd.to_numeric(decoys[column], errors="coerce")

    rows = []
    for candidate in structure_decoy_clinical_context.to_dict("records"):
        candidate_id = _text(candidate["candidate_id"])
        candidate_decoys = decoys.loc[decoys["candidate_id"].eq(candidate_id)]
        if candidate_decoys.empty:
            continue

        observed_decoys = candidate_decoys.loc[
            candidate_decoys["observed_cross_dock_completed"]
        ]
        observed_margins = observed_decoys[
            "observed_iptm_minus_decoy_median"
        ].dropna()
        observed_count = int(candidate["observed_decoy_group_count"])
        supported_count = int(candidate["observed_beat_all_decoy_count"])

        row = {
            "support_call": DECOY_CLONE_SUPPORT_CALLS.get(
                _text(candidate["boltz_decoy_signal"]),
                "not_tested",
            ),
            "candidate_rank": int(candidate["candidate_rank"]),
            "structure_selection_rank": _decoy_evidence_structure_rank(
                candidate,
                candidate_decoys,
            ),
            "candidate_id": candidate_id,
            "boltz_batches": _atlas_boltz_batches(candidate_decoys),
            "candidate_tier": candidate["candidate_tier"],
            "triage_score": int(candidate["triage_score"]),
            "ls_clone_id": candidate["ls_clone_id"],
            "ls_epitope": candidate["ls_epitope"],
            "viral_antigen_species": candidate["viral_antigen_species"],
            "viral_epitope": candidate["viral_epitope"],
            "exact_cdr3b_reuse": _bool(candidate["exact_cdr3b_reuse"]),
            "observed_direction_count": observed_count,
            "supported_direction_count": supported_count,
            "contested_direction_count": observed_count - supported_count,
            "completed_decoy_count": int(candidate["completed_decoy_count"]),
            "best_observed_iptm_margin": (
                float(observed_margins.max()) if len(observed_margins) else np.nan
            ),
            "worst_observed_iptm_margin": (
                float(observed_margins.min()) if len(observed_margins) else np.nan
            ),
            "survivor_previvor_blood_count": int(
                candidate["survivor_blood_count"]
            )
            + int(candidate["previvor_blood_count"]),
            "tumor_ta_count": int(candidate["tumor_adca_count"])
            + int(candidate["premalignant_ta_count"]),
            "mmrd_crc_associated": _bool(candidate["mmrd_crc_associated"]),
            "is_public": _bool(candidate["is_public"]),
        }
        for decoy_kind, prefix in DECOY_EVIDENCE_DIRECTIONS:
            row.update(
                _decoy_evidence_direction_fields(
                    prefix,
                    candidate_decoys.loc[candidate_decoys["decoy_kind"].eq(decoy_kind)],
                )
            )
        rows.append(row)

    if not rows:
        return pd.DataFrame(columns=STRUCTURE_DECOY_EVIDENCE_ATLAS_COLUMNS)

    atlas = pd.DataFrame(rows)
    atlas["support_rank"] = (
        atlas["support_call"].map(DECOY_CLONE_SUPPORT_ORDER).fillna(99).astype(int)
    )
    atlas = (
        atlas.sort_values(
            [
                "support_rank",
                "candidate_rank",
                "structure_selection_rank",
                "candidate_id",
            ]
        )
        .drop(columns="support_rank")
        .reset_index(drop=True)
    )
    atlas["evidence_rank"] = np.arange(1, len(atlas) + 1)
    return atlas.loc[:, STRUCTURE_DECOY_EVIDENCE_ATLAS_COLUMNS]


def build_clinical_source_enrichment(
    recurrent_clonotypes: pd.DataFrame,
    clinical_clone_summary: pd.DataFrame,
    structure_decoy_clone_context: pd.DataFrame,
) -> pd.DataFrame:
    """Compare blood-vs-tissue source skew against all recurrent LS TCRs."""
    if recurrent_clonotypes.empty:
        return pd.DataFrame(columns=CLINICAL_SOURCE_ENRICHMENT_COLUMNS)

    groups = [
        (
            "all_recurrent_clonotypes",
            "All recurrent LS TCRs",
            recurrent_clonotypes,
        )
    ]

    if not clinical_clone_summary.empty:
        groups.extend(
            [
                (
                    "validated_table_s7",
                    "Validated Table S7 TCRs",
                    clinical_clone_summary,
                ),
                (
                    "exact_viral_cdr3b_reuse",
                    "Exact viral CDR3-beta reuse",
                    clinical_clone_summary.loc[
                        clinical_clone_summary["has_exact_cdr3b_reuse"].map(_bool)
                    ],
                ),
                (
                    "structure_ready",
                    "Structure-ready viral candidates",
                    clinical_clone_summary.loc[
                        clinical_clone_summary[
                            "has_structure_ready_candidate"
                        ].map(_bool)
                    ],
                ),
            ]
        )

    if not structure_decoy_clone_context.empty:
        groups.extend(
            [
                (
                    "boltz_decoy_tested",
                    "Boltz decoy-tested clones",
                    structure_decoy_clone_context.loc[
                        pd.to_numeric(
                            structure_decoy_clone_context["decoy_candidate_count"],
                            errors="coerce",
                        ).gt(0)
                    ],
                ),
                (
                    "boltz_observed_cross_dock",
                    "Boltz-observed cross-docks",
                    structure_decoy_clone_context.loc[
                        pd.to_numeric(
                            structure_decoy_clone_context[
                                "observed_decoy_candidate_count"
                            ],
                            errors="coerce",
                        ).gt(0)
                    ],
                ),
                (
                    "boltz_observed_beats_decoys",
                    "Boltz observed beats decoys",
                    structure_decoy_clone_context.loc[
                        pd.to_numeric(
                            structure_decoy_clone_context[
                                "beat_all_decoy_candidate_count"
                            ],
                            errors="coerce",
                        ).gt(0)
                    ],
                ),
            ]
        )

    background = _clinical_source_counts(recurrent_clonotypes)
    rows = []
    for group_id, group_label, group in groups:
        if group.empty:
            continue

        counts = _clinical_source_counts(group)
        rows.append(
            {
                "group_id": group_id,
                "group_label": group_label,
                "clone_count": _clinical_group_size(group),
                **counts,
                **_clinical_source_enrichment_stats(counts, background),
            }
        )

    return pd.DataFrame(rows, columns=CLINICAL_SOURCE_ENRICHMENT_COLUMNS)


def build_recurrent_viral_neighbor_clinical_summary(
    recurrent_clonotypes: pd.DataFrame,
    recurrent_viral_neighbors: pd.DataFrame,
    ls_epitopes: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize viral-neighbor status for every HLA-typed recurrent LS clonotype."""
    if recurrent_clonotypes.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_CLINICAL_COLUMNS)

    summary = _prepare_recurrent_clinical_rows(recurrent_clonotypes, ls_epitopes)
    if summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_CLINICAL_COLUMNS)

    neighbor_summary = _summarize_recurrent_neighbors(recurrent_viral_neighbors)
    if not neighbor_summary.empty:
        summary = summary.merge(neighbor_summary, on="ls_recurrent_id", how="left")

    count_columns = (
        "viral_neighbor_count",
        "exact_viral_cdr3b_reuse_count",
        "unique_viral_species",
    )
    for column in count_columns:
        if column not in summary.columns:
            summary[column] = 0
        summary[column] = pd.to_numeric(summary[column], errors="coerce").fillna(0).astype(int)

    for column in (
        "nearest_cdr3b_edit_distance",
        "best_cdr3b_edit_similarity",
        "best_peptide_edit_similarity",
        "best_viral_antigen_species",
        "best_viral_epitope",
    ):
        if column not in summary.columns:
            summary[column] = ""
        summary[column] = summary[column].fillna("")

    summary["has_viral_neighbor"] = summary["viral_neighbor_count"].gt(0)
    summary["has_exact_viral_cdr3b_reuse"] = (
        summary["exact_viral_cdr3b_reuse_count"].gt(0)
    )

    return (
        summary.loc[:, RECURRENT_VIRAL_CLINICAL_COLUMNS]
        .sort_values(
            [
                "has_viral_neighbor",
                "nearest_cdr3b_edit_distance",
                "best_cdr3b_edit_similarity",
                "epitope_id",
                "clonotype_id",
            ],
            ascending=[False, True, False, True, True],
        )
        .reset_index(drop=True)
    )


def build_recurrent_viral_feature_enrichment(
    recurrent_viral_clinical_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Compare clinical features for recurrent LS TCRs with and without viral neighbors."""
    if recurrent_viral_clinical_summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_FEATURE_ENRICHMENT_COLUMNS)

    viral = recurrent_viral_clinical_summary.loc[
        recurrent_viral_clinical_summary["has_viral_neighbor"].map(_bool)
    ]
    non_viral = recurrent_viral_clinical_summary.loc[
        ~recurrent_viral_clinical_summary["has_viral_neighbor"].map(_bool)
    ]

    rows = []
    for feature_id, feature_label in RECURRENT_VIRAL_FEATURES:
        viral_count = int(_recurrent_feature_mask(viral, feature_id).sum())
        non_viral_count = int(_recurrent_feature_mask(non_viral, feature_id).sum())
        rows.append(
            {
                "feature_id": feature_id,
                "feature_label": feature_label,
                "viral_neighbor_positive": viral_count,
                "viral_neighbor_total": len(viral),
                "viral_neighbor_fraction": (
                    viral_count / len(viral) if len(viral) else float("nan")
                ),
                "non_neighbor_positive": non_viral_count,
                "non_neighbor_total": len(non_viral),
                "non_neighbor_fraction": (
                    non_viral_count / len(non_viral)
                    if len(non_viral)
                    else float("nan")
                ),
                **_binary_feature_enrichment_stats(
                    viral_count,
                    len(viral),
                    non_viral_count,
                    len(non_viral),
                ),
            }
        )

    return pd.DataFrame(rows, columns=RECURRENT_VIRAL_FEATURE_ENRICHMENT_COLUMNS)


def build_recurrent_viral_stratified_null(
    recurrent_viral_clinical_summary: pd.DataFrame,
    permutation_count: int = 1000,
    random_state: int = 13,
) -> pd.DataFrame:
    """Shuffle viral-neighbor status within HLA, CDR3-beta length, and public strata."""
    if permutation_count <= 0:
        raise ValueError("permutation_count must be positive.")
    if recurrent_viral_clinical_summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS)

    data = recurrent_viral_clinical_summary.reset_index(drop=True)
    observed_labels = data["has_viral_neighbor"].map(_bool).to_numpy(dtype=bool)
    strata = _recurrent_viral_neighbor_null_strata(data)
    viral_neighbor_total = int(observed_labels.sum())
    stratum_count = len(strata)
    variable_stratum_count = sum(
        0 < observed_labels[stratum].sum() < len(stratum)
        for stratum in strata
    )
    feature_masks = {
        feature_id: _recurrent_feature_mask(data, feature_id).to_numpy(dtype=bool)
        for feature_id, _ in RECURRENT_VIRAL_STRATIFIED_NULL_FEATURES
    }
    observed_counts = {
        feature_id: int((mask & observed_labels).sum())
        for feature_id, mask in feature_masks.items()
    }
    null_counts = _permuted_feature_counts(
        observed_labels=observed_labels,
        feature_masks=feature_masks,
        strata=strata,
        permutation_count=permutation_count,
        random_state=random_state,
    )

    rows = []
    for feature_id, feature_label in RECURRENT_VIRAL_STRATIFIED_NULL_FEATURES:
        observed = observed_counts[feature_id]
        null = null_counts[feature_id]
        rows.append(
            {
                "feature_id": feature_id,
                "feature_label": feature_label,
                "observed_positive": observed,
                "viral_neighbor_total": viral_neighbor_total,
                "observed_fraction": (
                    observed / viral_neighbor_total
                    if viral_neighbor_total
                    else float("nan")
                ),
                "null_mean_positive": float(null.mean()),
                "null_median_positive": float(np.median(null)),
                "null_p05_positive": float(np.quantile(null, 0.05)),
                "null_p95_positive": float(np.quantile(null, 0.95)),
                "null_median_fraction": (
                    float(np.median(null)) / viral_neighbor_total
                    if viral_neighbor_total
                    else float("nan")
                ),
                "empirical_p_ge": (
                    1 + int(np.sum(null >= observed))
                )
                / (permutation_count + 1),
                "stratum_count": stratum_count,
                "variable_stratum_count": variable_stratum_count,
                "permutation_count": permutation_count,
            }
        )

    return pd.DataFrame(rows, columns=RECURRENT_VIRAL_STRATIFIED_NULL_COLUMNS)


def build_recurrent_viral_beta_group_summary(
    recurrent_viral_clinical_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Collapse broad recurrent LS rows to epitope-specific TCR-beta groups."""
    if recurrent_viral_clinical_summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_BETA_GROUP_COLUMNS)

    data = recurrent_viral_clinical_summary.copy()
    group_columns = ("epitope_id", "hla", "cdr3b", "trbv", "trbj")
    for column in group_columns:
        data[column] = data[column].map(_text)

    data = data.loc[data["hla"].ne("") & data["cdr3b"].ne("")]
    if data.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_BETA_GROUP_COLUMNS)

    data["_beta_group_id"] = [
        _recurrent_viral_beta_group_id(group_key)
        for group_key in data.loc[:, group_columns].itertuples(index=False, name=None)
    ]

    for column in ("cdr3a", "sample_id", "expansion_category"):
        data[column] = data[column].map(_text)

    for column in (
        "present_in_survivors",
        "present_in_previvors",
        "is_public",
        "is_dual_reactive",
        "has_viral_neighbor",
        "has_exact_viral_cdr3b_reuse",
    ):
        data[f"_{column}"] = data[column].map(_bool)

    for column in (
        "survivor_blood_count",
        "previvor_blood_count",
        "tumor_adca_count",
        "premalignant_ta_count",
        "mmrd_crc_overlap_count",
        "dual_reactive_count",
        "viral_neighbor_count",
        "exact_viral_cdr3b_reuse_count",
        "unique_viral_species",
    ):
        data[f"_{column}"] = pd.to_numeric(
            data[column],
            errors="coerce",
        ).fillna(0)

    for column in ("frequency", "proportion"):
        data[f"_{column}"] = pd.to_numeric(
            data[column],
            errors="coerce",
        ).fillna(0)

    data["_nearest"] = pd.to_numeric(
        data["nearest_cdr3b_edit_distance"],
        errors="coerce",
    ).fillna(np.inf)
    data["_cdr3b_similarity"] = pd.to_numeric(
        data["best_cdr3b_edit_similarity"],
        errors="coerce",
    ).fillna(-np.inf)
    data["_peptide_similarity"] = pd.to_numeric(
        data["best_peptide_edit_similarity"],
        errors="coerce",
    ).fillna(-np.inf)

    ranked = data.sort_values(
        [
            "_has_viral_neighbor",
            "_nearest",
            "_cdr3b_similarity",
            "_peptide_similarity",
            "clonotype_id",
            "sample_id",
        ],
        ascending=[False, True, False, False, True, True],
    )
    best = ranked.drop_duplicates(list(group_columns)).set_index(list(group_columns))

    grouped = data.groupby(list(group_columns), dropna=False, sort=True)
    summary = grouped.agg(
        beta_group_id=("_beta_group_id", "first"),
        recurrent_row_count=("clonotype_id", "size"),
        sample_count=("sample_id", _nonempty_nunique),
        unique_cdr3a_count=("cdr3a", _nonempty_nunique),
        survivor_blood_count=("_survivor_blood_count", "max"),
        previvor_blood_count=("_previvor_blood_count", "max"),
        tumor_adca_count=("_tumor_adca_count", "max"),
        premalignant_ta_count=("_premalignant_ta_count", "max"),
        mmrd_crc_overlap_count=("_mmrd_crc_overlap_count", "max"),
        present_in_survivors=("_present_in_survivors", "max"),
        present_in_previvors=("_present_in_previvors", "max"),
        is_public=("_is_public", "max"),
        is_dual_reactive=("_is_dual_reactive", "max"),
        dual_reactive_count=("_dual_reactive_count", "max"),
        frequency=("_frequency", "max"),
        proportion=("_proportion", "max"),
        expansion_category=("expansion_category", _joined_unique_text),
        has_viral_neighbor=("_has_viral_neighbor", "max"),
        viral_neighbor_count=("_viral_neighbor_count", "max"),
        exact_viral_cdr3b_reuse_count=(
            "_exact_viral_cdr3b_reuse_count",
            "max",
        ),
        has_exact_viral_cdr3b_reuse=("_has_exact_viral_cdr3b_reuse", "max"),
        unique_viral_species=("_unique_viral_species", "max"),
    )
    for source, target in (
        ("cdr3a", "representative_cdr3a"),
        ("trav", "representative_trav"),
        ("traj", "representative_traj"),
        ("nearest_cdr3b_edit_distance", "nearest_cdr3b_edit_distance"),
        ("best_cdr3b_edit_similarity", "best_cdr3b_edit_similarity"),
        ("best_peptide_edit_similarity", "best_peptide_edit_similarity"),
        ("best_viral_antigen_species", "best_viral_antigen_species"),
        ("best_viral_epitope", "best_viral_epitope"),
    ):
        summary[target] = best[source]

    no_neighbor = ~summary["has_viral_neighbor"]
    for column in (
        "nearest_cdr3b_edit_distance",
        "best_cdr3b_edit_similarity",
        "best_peptide_edit_similarity",
        "best_viral_antigen_species",
        "best_viral_epitope",
    ):
        summary[column] = summary[column].astype(object)
        summary.loc[no_neighbor, column] = ""

    for column in (
        "survivor_blood_count",
        "previvor_blood_count",
        "tumor_adca_count",
        "premalignant_ta_count",
        "mmrd_crc_overlap_count",
        "dual_reactive_count",
        "viral_neighbor_count",
        "exact_viral_cdr3b_reuse_count",
        "unique_viral_species",
    ):
        summary[column] = summary[column].astype(int)

    return (
        summary.reset_index()
        .assign(
            _nearest_sort=lambda df: pd.to_numeric(
                df["nearest_cdr3b_edit_distance"],
                errors="coerce",
            ).fillna(np.inf),
            _cdr3b_similarity_sort=lambda df: pd.to_numeric(
                df["best_cdr3b_edit_similarity"],
                errors="coerce",
            ).fillna(-np.inf),
        )
        .sort_values(
            [
                "has_viral_neighbor",
                "_nearest_sort",
                "_cdr3b_similarity_sort",
                "epitope_id",
                "cdr3b",
            ],
            ascending=[False, True, False, True, True],
        )
        .loc[:, RECURRENT_VIRAL_BETA_GROUP_COLUMNS]
        .reset_index(drop=True)
    )


def build_recurrent_viral_target_summary(
    beta_group_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize best public viral targets for recurrent LS TCR-beta groups."""
    if beta_group_summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_TARGET_COLUMNS)

    data = beta_group_summary.loc[beta_group_summary["has_viral_neighbor"].map(_bool)]
    data = data.copy()
    group_columns = (
        "best_viral_antigen_species",
        "best_viral_epitope",
        "epitope_id",
    )
    for column in group_columns:
        data[column] = data[column].map(_text)
    data = data.loc[
        data["best_viral_antigen_species"].ne("")
        & data["best_viral_epitope"].ne("")
    ]
    if data.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_TARGET_COLUMNS)

    rows = []
    for group_key, group in data.groupby(list(group_columns), dropna=False, sort=True):
        species, viral_epitope, ls_epitope = map(_text, group_key)
        survivor = pd.to_numeric(
            group["survivor_blood_count"],
            errors="coerce",
        ).fillna(0)
        previvor = pd.to_numeric(
            group["previvor_blood_count"],
            errors="coerce",
        ).fillna(0)
        tumor = pd.to_numeric(group["tumor_adca_count"], errors="coerce").fillna(0)
        premalignant = pd.to_numeric(
            group["premalignant_ta_count"],
            errors="coerce",
        ).fillna(0)
        mmrd_crc = pd.to_numeric(
            group["mmrd_crc_overlap_count"],
            errors="coerce",
        ).fillna(0)
        rows.append(
            {
                "viral_target_id": _recurrent_viral_target_id(
                    species,
                    viral_epitope,
                    ls_epitope,
                ),
                "viral_antigen_species": species,
                "viral_epitope": viral_epitope,
                "ls_epitope": ls_epitope,
                "beta_group_count": len(group),
                "sample_count_sum": _sum_int(group, "sample_count"),
                "exact_beta_group_count": _sum_bool(
                    group["has_exact_viral_cdr3b_reuse"],
                ),
                "blood_beta_group_count": int(((survivor + previvor) > 0).sum()),
                "survivor_blood_beta_group_count": int((survivor > 0).sum()),
                "previvor_blood_beta_group_count": int((previvor > 0).sum()),
                "tumor_or_ta_beta_group_count": int(((tumor + premalignant) > 0).sum()),
                "mmrd_crc_beta_group_count": int((mmrd_crc > 0).sum()),
                "public_beta_group_count": _sum_bool(group["is_public"]),
                "dual_reactive_beta_group_count": _sum_bool(group["is_dual_reactive"]),
                "min_cdr3b_edit_distance": _min_float(
                    group,
                    "nearest_cdr3b_edit_distance",
                ),
                "median_best_cdr3b_edit_similarity": _median_float(
                    group,
                    "best_cdr3b_edit_similarity",
                ),
                "median_best_peptide_edit_similarity": _median_float(
                    group,
                    "best_peptide_edit_similarity",
                ),
            }
        )

    return (
        pd.DataFrame(rows, columns=RECURRENT_VIRAL_TARGET_COLUMNS)
        .sort_values(
            [
                "beta_group_count",
                "exact_beta_group_count",
                "viral_antigen_species",
                "viral_epitope",
                "ls_epitope",
            ],
            ascending=[False, False, True, True, True],
        )
        .reset_index(drop=True)
    )


def build_recurrent_viral_species_sensitivity(
    recurrent_viral_clinical_summary: pd.DataFrame,
    recurrent_viral_neighbors: pd.DataFrame,
    withheld_species: Sequence[str] | None = None,
    permutation_count: int = 1000,
    random_state: int = 13,
) -> pd.DataFrame:
    """Rerun the beta-group matched null after withholding viral species."""
    if permutation_count <= 0:
        raise ValueError("permutation_count must be positive.")
    if recurrent_viral_clinical_summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_SPECIES_SENSITIVITY_COLUMNS)

    baseline_beta_groups = build_recurrent_viral_beta_group_summary(
        recurrent_viral_clinical_summary
    )
    if baseline_beta_groups.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_SPECIES_SENSITIVITY_COLUMNS)

    species = (
        _unique_neighbor_species(recurrent_viral_neighbors)
        if withheld_species is None
        else tuple(
            dict.fromkeys(_text(value) for value in withheld_species if _text(value))
        )
    )

    rows = []
    baseline_viral_total = 0
    for species_index, species_to_withhold in enumerate(("", *species)):
        neighbors = _withhold_viral_species(
            recurrent_viral_neighbors,
            species_to_withhold,
        )
        beta_groups = _relabel_recurrent_viral_beta_groups(
            baseline_beta_groups,
            neighbors,
        )
        has_neighbor = beta_groups["has_viral_neighbor"].map(_bool)
        viral_total = int(has_neighbor.sum())
        if not species_to_withhold:
            baseline_viral_total = viral_total

        null = build_recurrent_viral_stratified_null(
            recurrent_viral_clinical_summary=beta_groups,
            permutation_count=permutation_count,
            random_state=random_state + species_index,
        )
        retained_species = beta_groups.loc[
            has_neighbor,
            "best_viral_antigen_species",
        ].map(_text)
        exact_total = int(
            beta_groups.loc[
                has_neighbor,
                "has_exact_viral_cdr3b_reuse",
            ].map(_bool).sum()
        )

        for row in null.to_dict("records"):
            rows.append(
                {
                    "withheld_species": species_to_withhold or "none",
                    "retained_species_count": int(
                        retained_species.loc[retained_species.ne("")].nunique()
                    ),
                    "lost_viral_neighbor_beta_groups": (
                        baseline_viral_total - viral_total
                    ),
                    "beta_group_total": len(beta_groups),
                    "exact_beta_group_total": exact_total,
                    **row,
                }
            )

    return pd.DataFrame(rows, columns=RECURRENT_VIRAL_SPECIES_SENSITIVITY_COLUMNS)


def build_recurrent_viral_epitope_sensitivity(
    beta_group_summary: pd.DataFrame,
    withheld_epitopes: Sequence[str] | None = None,
    permutation_count: int = 1000,
    random_state: int = 13,
) -> pd.DataFrame:
    """Rerun the beta-group matched null after withholding LS neoepitopes."""
    if permutation_count <= 0:
        raise ValueError("permutation_count must be positive.")
    if beta_group_summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_EPITOPE_SENSITIVITY_COLUMNS)

    epitopes = (
        _unique_epitopes(beta_group_summary)
        if withheld_epitopes is None
        else tuple(
            dict.fromkeys(_text(value) for value in withheld_epitopes if _text(value))
        )
    )

    rows = []
    baseline_viral_total = 0
    for epitope_index, epitope_to_withhold in enumerate(("", *epitopes)):
        beta_groups = _withhold_ls_epitope(beta_group_summary, epitope_to_withhold)
        has_neighbor = beta_groups["has_viral_neighbor"].map(_bool)
        viral_total = int(has_neighbor.sum())
        if not epitope_to_withhold:
            baseline_viral_total = viral_total

        null = build_recurrent_viral_stratified_null(
            recurrent_viral_clinical_summary=beta_groups,
            permutation_count=permutation_count,
            random_state=random_state + epitope_index,
        )
        retained_epitopes = beta_groups["epitope_id"].map(_text)
        exact_total = int(
            beta_groups.loc[
                has_neighbor,
                "has_exact_viral_cdr3b_reuse",
            ].map(_bool).sum()
        )

        for row in null.to_dict("records"):
            rows.append(
                {
                    "withheld_epitope": epitope_to_withhold or "none",
                    "retained_epitope_count": int(
                        retained_epitopes.loc[retained_epitopes.ne("")].nunique()
                    ),
                    "lost_viral_neighbor_beta_groups": (
                        baseline_viral_total - viral_total
                    ),
                    "beta_group_total": len(beta_groups),
                    "exact_beta_group_total": exact_total,
                    **row,
                }
            )

    return pd.DataFrame(rows, columns=RECURRENT_VIRAL_EPITOPE_SENSITIVITY_COLUMNS)


def build_recurrent_viral_sample_sensitivity(
    recurrent_viral_clinical_summary: pd.DataFrame,
    withheld_samples: Sequence[str] | None = None,
    max_withheld_samples: int | None = 12,
    permutation_count: int = 1000,
    random_state: int = 13,
) -> pd.DataFrame:
    """Rerun the beta-group matched null after withholding discovery samples."""
    if max_withheld_samples is not None and max_withheld_samples <= 0:
        raise ValueError("max_withheld_samples must be positive or None.")
    if permutation_count <= 0:
        raise ValueError("permutation_count must be positive.")
    if recurrent_viral_clinical_summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_SAMPLE_SENSITIVITY_COLUMNS)

    samples = (
        _ranked_viral_neighbor_samples(
            recurrent_viral_clinical_summary,
            max_samples=max_withheld_samples,
        )
        if withheld_samples is None
        else tuple(
            dict.fromkeys(_text(value) for value in withheld_samples if _text(value))
        )
    )

    rows = []
    baseline_viral_total = 0
    for sample_index, sample_to_withhold in enumerate(("", *samples)):
        retained_clinical_summary = _withhold_sample(
            recurrent_viral_clinical_summary,
            sample_to_withhold,
        )
        beta_groups = build_recurrent_viral_beta_group_summary(
            retained_clinical_summary
        )
        if beta_groups.empty:
            continue

        retained_samples = retained_clinical_summary["sample_id"].map(_text)
        has_neighbor = beta_groups["has_viral_neighbor"].map(_bool)
        viral_total = int(has_neighbor.sum())
        if not sample_to_withhold:
            baseline_viral_total = viral_total

        null = build_recurrent_viral_stratified_null(
            recurrent_viral_clinical_summary=beta_groups,
            permutation_count=permutation_count,
            random_state=random_state + sample_index,
        )
        exact_total = int(
            beta_groups.loc[
                has_neighbor,
                "has_exact_viral_cdr3b_reuse",
            ].map(_bool).sum()
        )

        for row in null.to_dict("records"):
            rows.append(
                {
                    "withheld_sample_id": sample_to_withhold or "none",
                    "retained_sample_count": int(
                        retained_samples.loc[retained_samples.ne("")].nunique()
                    ),
                    "lost_viral_neighbor_beta_groups": (
                        baseline_viral_total - viral_total
                    ),
                    "beta_group_total": len(beta_groups),
                    "exact_beta_group_total": exact_total,
                    **row,
                }
            )

    return pd.DataFrame(rows, columns=RECURRENT_VIRAL_SAMPLE_SENSITIVITY_COLUMNS)


def build_recurrent_viral_target_sensitivity(
    recurrent_viral_clinical_summary: pd.DataFrame,
    recurrent_viral_neighbors: pd.DataFrame,
    withheld_targets: Sequence[str] | None = None,
    max_withheld_targets: int | None = 12,
    permutation_count: int = 1000,
    random_state: int = 13,
) -> pd.DataFrame:
    """Rerun the beta-group matched null after withholding viral targets."""
    if max_withheld_targets is not None and max_withheld_targets <= 0:
        raise ValueError("max_withheld_targets must be positive or None.")
    if permutation_count <= 0:
        raise ValueError("permutation_count must be positive.")
    if recurrent_viral_clinical_summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_TARGET_SENSITIVITY_COLUMNS)

    baseline_beta_groups = build_recurrent_viral_beta_group_summary(
        recurrent_viral_clinical_summary
    )
    if baseline_beta_groups.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_TARGET_SENSITIVITY_COLUMNS)

    targets = (
        _ranked_viral_neighbor_targets(
            recurrent_viral_neighbors,
            max_targets=max_withheld_targets,
        )
        if withheld_targets is None
        else tuple(
            dict.fromkeys(_text(value) for value in withheld_targets if _text(value))
        )
    )

    rows = []
    baseline_viral_total = 0
    for target_index, target_to_withhold in enumerate(("", *targets)):
        neighbors = _withhold_viral_target(
            recurrent_viral_neighbors,
            target_to_withhold,
        )
        beta_groups = _relabel_recurrent_viral_beta_groups(
            baseline_beta_groups,
            neighbors,
        )
        has_neighbor = beta_groups["has_viral_neighbor"].map(_bool)
        viral_total = int(has_neighbor.sum())
        if not target_to_withhold:
            baseline_viral_total = viral_total

        null = build_recurrent_viral_stratified_null(
            recurrent_viral_clinical_summary=beta_groups,
            permutation_count=permutation_count,
            random_state=random_state + target_index,
        )
        exact_total = int(
            beta_groups.loc[
                has_neighbor,
                "has_exact_viral_cdr3b_reuse",
            ].map(_bool).sum()
        )

        for row in null.to_dict("records"):
            rows.append(
                {
                    "withheld_viral_target": target_to_withhold or "none",
                    "retained_viral_target_count": len(
                        _unique_neighbor_targets(neighbors)
                    ),
                    "lost_viral_neighbor_beta_groups": (
                        baseline_viral_total - viral_total
                    ),
                    "beta_group_total": len(beta_groups),
                    "exact_beta_group_total": exact_total,
                    **row,
                }
            )

    return pd.DataFrame(rows, columns=RECURRENT_VIRAL_TARGET_SENSITIVITY_COLUMNS)


def build_recurrent_viral_vdjdb_sensitivity(
    recurrent_viral_clinical_summary: pd.DataFrame,
    recurrent_viral_neighbors: pd.DataFrame,
    min_vdjdb_scores: Sequence[int] = (0, 1, 2, 3),
    permutation_count: int = 1000,
    random_state: int = 13,
) -> pd.DataFrame:
    """Rerun the beta-group matched null after raising VDJdb score cutoffs."""
    if permutation_count <= 0:
        raise ValueError("permutation_count must be positive.")
    if any(score < 0 for score in min_vdjdb_scores):
        raise ValueError("min_vdjdb_scores must be nonnegative.")
    if recurrent_viral_clinical_summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_VDJDB_SENSITIVITY_COLUMNS)

    baseline_beta_groups = build_recurrent_viral_beta_group_summary(
        recurrent_viral_clinical_summary
    )
    if baseline_beta_groups.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_VDJDB_SENSITIVITY_COLUMNS)

    score_cutoffs = tuple(sorted({int(score) for score in min_vdjdb_scores}))
    rows = []
    baseline_viral_total = 0
    for score_index, min_score in enumerate(score_cutoffs):
        neighbors = _filter_recurrent_neighbors_by_vdjdb_score(
            recurrent_viral_neighbors,
            min_score,
        )
        beta_groups = _relabel_recurrent_viral_beta_groups(
            baseline_beta_groups,
            neighbors,
        )
        has_neighbor = beta_groups["has_viral_neighbor"].map(_bool)
        viral_total = int(has_neighbor.sum())
        if score_index == 0:
            baseline_viral_total = viral_total

        null = build_recurrent_viral_stratified_null(
            recurrent_viral_clinical_summary=beta_groups,
            permutation_count=permutation_count,
            random_state=random_state + score_index,
        )
        exact_total = int(
            beta_groups.loc[
                has_neighbor,
                "has_exact_viral_cdr3b_reuse",
            ].map(_bool).sum()
        )

        for row in null.to_dict("records"):
            rows.append(
                {
                    "min_vdjdb_score": min_score,
                    "retained_neighbor_count": len(neighbors),
                    "lost_viral_neighbor_beta_groups": (
                        baseline_viral_total - viral_total
                    ),
                    "beta_group_total": len(beta_groups),
                    "exact_beta_group_total": exact_total,
                    **row,
                }
            )

    return pd.DataFrame(rows, columns=RECURRENT_VIRAL_VDJDB_SENSITIVITY_COLUMNS)


def build_recurrent_viral_sample_burden(
    recurrent_viral_clinical_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Collapse recurrent LS viral-neighbor rows to discovery-sample burdens."""
    if recurrent_viral_clinical_summary.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_SAMPLE_BURDEN_COLUMNS)

    data = recurrent_viral_clinical_summary.copy()
    data["sample_id"] = data["sample_id"].map(_text)
    data = data.loc[data["sample_id"].ne("")]
    if data.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_SAMPLE_BURDEN_COLUMNS)

    rows = []
    for sample_id, sample_rows in data.groupby("sample_id", sort=True):
        beta_groups = build_recurrent_viral_beta_group_summary(sample_rows)
        if beta_groups.empty:
            continue

        has_neighbor = beta_groups["has_viral_neighbor"].map(_bool)
        viral = beta_groups.loc[has_neighbor]
        top_viral_species, top_viral_species_count = _top_text_count(
            viral["best_viral_antigen_species"]
        )
        top_ls_epitope, top_ls_epitope_count = _top_text_count(viral["epitope_id"])
        exact_total = int(
            viral["has_exact_viral_cdr3b_reuse"].map(_bool).sum()
        )

        rows.append(
            {
                "sample_id": sample_id,
                "table_s5_row_total": len(sample_rows),
                "beta_group_total": len(beta_groups),
                "viral_neighbor_beta_group_total": len(viral),
                "non_viral_beta_group_total": len(beta_groups) - len(viral),
                "viral_neighbor_fraction": len(viral) / len(beta_groups),
                "exact_beta_group_total": exact_total,
                "unique_ls_epitope_total": _nonempty_nunique(
                    beta_groups["epitope_id"]
                ),
                "unique_viral_species_total": _nonempty_nunique(
                    viral["best_viral_antigen_species"]
                ),
                "top_ls_epitope": top_ls_epitope,
                "top_ls_epitope_beta_group_count": top_ls_epitope_count,
                "top_viral_species": top_viral_species,
                "top_viral_species_beta_group_count": top_viral_species_count,
                "survivor_blood_beta_group_count": int(
                    _recurrent_feature_mask(beta_groups, "survivor_blood").sum()
                ),
                "previvor_blood_beta_group_count": int(
                    _recurrent_feature_mask(beta_groups, "previvor_blood").sum()
                ),
                "tumor_or_ta_beta_group_count": int(
                    _recurrent_feature_mask(beta_groups, "adca_or_ta").sum()
                ),
                "mmrd_crc_beta_group_count": int(
                    _recurrent_feature_mask(beta_groups, "mmrd_crc").sum()
                ),
            }
        )

    return (
        pd.DataFrame(rows, columns=RECURRENT_VIRAL_SAMPLE_BURDEN_COLUMNS)
        .sort_values(
            [
                "viral_neighbor_beta_group_total",
                "sample_id",
            ],
            ascending=[False, True],
        )
        .reset_index(drop=True)
    )


def build_recurrent_viral_feature_support(
    row_summary: pd.DataFrame,
    row_null: pd.DataFrame,
    beta_group_summary: pd.DataFrame,
    beta_group_null: pd.DataFrame,
    min_feature_positive: int = 50,
    min_viral_positive: int = 50,
) -> pd.DataFrame:
    """Count clinical-feature support for row-level and beta-group nulls."""
    if min_feature_positive <= 0:
        raise ValueError("min_feature_positive must be positive.")
    if min_viral_positive <= 0:
        raise ValueError("min_viral_positive must be positive.")

    rows = []
    for table_level, summary, null in (
        ("table_s5_rows", row_summary, row_null),
        ("beta_groups", beta_group_summary, beta_group_null),
    ):
        if summary.empty or null.empty:
            continue

        has_neighbor = summary["has_viral_neighbor"].map(_bool)
        feature_totals = {
            feature_id: int(_recurrent_feature_mask(summary, feature_id).sum())
            for feature_id, _ in RECURRENT_VIRAL_STRATIFIED_NULL_FEATURES
        }
        for row in null.to_dict("records"):
            feature_id = _text(row["feature_id"])
            feature_positive = feature_totals[feature_id]
            viral_positive = int(row["observed_positive"])
            support_status = (
                "ok"
                if feature_positive >= min_feature_positive
                and viral_positive >= min_viral_positive
                else "low_support"
            )
            rows.append(
                {
                    "table_level": table_level,
                    "feature_id": feature_id,
                    "feature_label": row["feature_label"],
                    "entry_total": len(summary),
                    "feature_positive_total": feature_positive,
                    "viral_neighbor_total": int(has_neighbor.sum()),
                    "viral_neighbor_positive": viral_positive,
                    "feature_positive_fraction": feature_positive / len(summary),
                    "viral_neighbor_fraction": float(row["observed_fraction"]),
                    "null_median_positive": float(row["null_median_positive"]),
                    "null_p05_positive": float(row["null_p05_positive"]),
                    "null_p95_positive": float(row["null_p95_positive"]),
                    "empirical_p_ge": float(row["empirical_p_ge"]),
                    "support_status": support_status,
                }
            )

    return pd.DataFrame(rows, columns=RECURRENT_VIRAL_FEATURE_SUPPORT_COLUMNS)


def build_recurrent_viral_endpoint_readiness(
    sample_burden: pd.DataFrame,
    feature_support: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize which clinical endpoint claims the current LS scan can support."""
    if feature_support.empty:
        return pd.DataFrame(columns=RECURRENT_VIRAL_ENDPOINT_READINESS_COLUMNS)

    sample_total = (
        _nonempty_nunique(sample_burden["sample_id"])
        if not sample_burden.empty and "sample_id" in sample_burden.columns
        else 0
    )
    support_rows = {
        _text(row["feature_id"]): row
        for row in feature_support.loc[
            feature_support["table_level"].map(_text).eq("beta_groups")
        ].to_dict("records")
    }

    rows = []
    for (
        feature_id,
        endpoint_id,
        endpoint_label,
        question,
        needed_next,
    ) in RECURRENT_VIRAL_ENDPOINT_FEATURES:
        support = support_rows.get(feature_id)
        if support is None:
            continue

        viral_positive = int(support["viral_neighbor_positive"])
        viral_total = int(support["viral_neighbor_total"])
        support_status = _text(support["support_status"])
        rows.append(
            {
                "endpoint_id": endpoint_id,
                "endpoint_label": endpoint_label,
                "clinical_question": question,
                "analysis_unit": "source-annotated beta groups",
                "available_sample_total": sample_total,
                "entry_total": int(support["entry_total"]),
                "feature_positive_total": int(support["feature_positive_total"]),
                "viral_neighbor_total": viral_total,
                "viral_neighbor_positive": viral_positive,
                "support_status": support_status,
                "endpoint_status": (
                    "source_annotation_supported"
                    if support_status == "ok"
                    else "source_annotation_low_support"
                ),
                "current_readout": (
                    f"{viral_positive}/{viral_total} exact/near viral-neighbor "
                    f"beta groups have this source annotation."
                ),
                "needed_next": needed_next,
            }
        )

    rows.extend(
        {
            "endpoint_id": endpoint_id,
            "endpoint_label": endpoint_label,
            "clinical_question": question,
            "analysis_unit": analysis_unit,
            "available_sample_total": sample_total,
            "entry_total": 0,
            "feature_positive_total": 0,
            "viral_neighbor_total": 0,
            "viral_neighbor_positive": 0,
            "support_status": "missing",
            "endpoint_status": "missing_outcome_data",
            "current_readout": "No donor-outcome-matched endpoint is available.",
            "needed_next": needed_next,
        }
        for (
            endpoint_id,
            endpoint_label,
            question,
            analysis_unit,
            needed_next,
        ) in RECURRENT_VIRAL_MISSING_ENDPOINTS
    )

    return pd.DataFrame(rows, columns=RECURRENT_VIRAL_ENDPOINT_READINESS_COLUMNS)


def build_structure_clinical_metrics(
    pair_geometry: pd.DataFrame,
    contact_overlap: pd.DataFrame,
    cross_dock_contact_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Collapse native and cross-docked Boltz outputs to one row per candidate."""
    native = _native_structure_clinical_metrics(pair_geometry, contact_overlap)
    cross_dock = _cross_dock_structure_clinical_metrics(cross_dock_contact_summary)
    columns = [
        *STRUCTURE_CLINICAL_NATIVE_COLUMNS,
        *STRUCTURE_CLINICAL_CROSS_DOCK_COLUMNS[1:],
    ]
    if native.empty:
        return cross_dock.reindex(columns=columns, fill_value="")
    if cross_dock.empty:
        return native.reindex(columns=columns, fill_value="")

    return native.merge(cross_dock, on="candidate_id", how="outer").loc[:, columns]


def build_candidate_clinical_overlap(
    candidate_shortlist: pd.DataFrame,
    validated_tcrs: pd.DataFrame,
) -> pd.DataFrame:
    """Join each LS-vs-viral candidate pair to LS clinical overlap annotations."""
    if candidate_shortlist.empty:
        return pd.DataFrame(columns=CANDIDATE_CLINICAL_OVERLAP_COLUMNS)

    clinical = _validated_clinical_context(validated_tcrs)
    if clinical.empty:
        return pd.DataFrame(columns=CANDIDATE_CLINICAL_OVERLAP_COLUMNS)

    ranked = _ranked_candidates(candidate_shortlist)
    overlap = ranked.merge(
        clinical.loc[:, ["ls_clone_id", *CLINICAL_FIELDS]],
        on="ls_clone_id",
        how="left",
    )
    return overlap.loc[:, CANDIDATE_CLINICAL_OVERLAP_COLUMNS]


def build_clinical_clone_summary(
    validated_tcrs: pd.DataFrame,
    candidate_shortlist: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize best viral-neighbor evidence for every validated LS TCR clone."""
    clinical = _validated_clinical_context(validated_tcrs)
    if clinical.empty:
        return pd.DataFrame(columns=CLINICAL_CLONE_SUMMARY_COLUMNS)

    candidate_summary = _candidate_summary_by_clone(candidate_shortlist)
    summary = clinical.merge(candidate_summary, on="ls_clone_id", how="left")

    for column in ("candidate_count", "exact_cdr3b_reuse_count"):
        summary[column] = summary[column].fillna(0).astype(int)
    for column in (
        "has_exact_cdr3b_reuse",
        "has_same_trbv",
        "has_same_trbj",
        "has_structure_ready_candidate",
    ):
        summary[column] = summary[column].map(_bool)
    for column in (
        "best_candidate_rank",
        "best_triage_score",
        "best_candidate_tier",
        "best_viral_antigen_species",
        "best_viral_epitope",
        "best_cdr3b_edit_distance",
        "best_cdr3b_edit_similarity",
    ):
        summary[column] = summary[column].fillna("")

    summary["has_viral_candidate"] = summary["candidate_count"].gt(0)
    return (
        summary.loc[:, CLINICAL_CLONE_SUMMARY_COLUMNS]
        .sort_values(
            ["has_viral_candidate", "best_candidate_rank", "ls_clone_id"],
            ascending=[False, True, True],
        )
        .reset_index(drop=True)
    )


def summarize_clinical_groups(clone_summary: pd.DataFrame) -> pd.DataFrame:
    """Compare clinical overlap counts for exact versus near-only viral candidates."""
    if clone_summary.empty:
        return pd.DataFrame(columns=CLINICAL_GROUP_SUMMARY_COLUMNS)

    grouped = (
        clone_summary.assign(
            mmrd_crc_associated=lambda df: df["mmrd_crc_associated"].map(_bool),
            is_public=lambda df: df["is_public"].map(_bool),
            is_dual_reactive=lambda df: df["is_dual_reactive"].map(_bool),
        )
        .groupby("has_exact_cdr3b_reuse", dropna=False)
        .agg(
            clone_count=("ls_clone_id", "nunique"),
            candidate_count_sum=("candidate_count", "sum"),
            structure_ready_clone_count=("has_structure_ready_candidate", "sum"),
            survivor_blood_count_sum=("survivor_blood_count", "sum"),
            previvor_blood_count_sum=("previvor_blood_count", "sum"),
            tumor_adca_count_sum=("tumor_adca_count", "sum"),
            premalignant_ta_count_sum=("premalignant_ta_count", "sum"),
            mmrd_crc_associated_count=("mmrd_crc_associated", "sum"),
            public_count=("is_public", "sum"),
            dual_reactive_count=("is_dual_reactive", "sum"),
        )
        .reset_index()
        .assign(
            exact_cdr3b_reuse_status=lambda df: df["has_exact_cdr3b_reuse"].map(
                {True: "with_exact_cdr3b_reuse", False: "near_only"}
            )
        )
        .sort_values("has_exact_cdr3b_reuse", ascending=False)
    )

    return grouped.loc[:, CLINICAL_GROUP_SUMMARY_COLUMNS].reset_index(drop=True)


def _candidate_summary_by_clone(candidate_shortlist: pd.DataFrame) -> pd.DataFrame:
    if candidate_shortlist.empty:
        return pd.DataFrame(columns=CLINICAL_CLONE_SUMMARY_COLUMNS)

    candidates = _ranked_candidates(candidate_shortlist)
    grouped = candidates.groupby("ls_clone_id", dropna=False)
    best = grouped.head(1).set_index("ls_clone_id")
    summary = grouped.agg(
        candidate_count=("candidate_id", "count"),
        exact_cdr3b_reuse_count=("exact_cdr3b_reuse", lambda values: values.map(_bool).sum()),
        has_exact_cdr3b_reuse=("exact_cdr3b_reuse", lambda values: values.map(_bool).any()),
        has_same_trbv=("same_trbv", lambda values: values.map(_bool).any()),
        has_same_trbj=("same_trbj", lambda values: values.map(_bool).any()),
        has_structure_ready_candidate=(
            "structure_ready",
            lambda values: values.map(_bool).any(),
        ),
    )

    for source, target in (
        ("candidate_rank", "best_candidate_rank"),
        ("triage_score", "best_triage_score"),
        ("candidate_tier", "best_candidate_tier"),
        ("viral_antigen_species", "best_viral_antigen_species"),
        ("viral_epitope", "best_viral_epitope"),
        ("best_cdr3b_edit_distance", "best_cdr3b_edit_distance"),
        ("best_cdr3b_edit_similarity", "best_cdr3b_edit_similarity"),
    ):
        summary[target] = best[source]

    return summary.reset_index()


def _summarize_boltz_decoy_null(boltz_decoy_null: pd.DataFrame) -> pd.DataFrame:
    decoys = boltz_decoy_null.copy()
    decoys["observed_cross_dock_completed"] = decoys[
        "observed_cross_dock_completed"
    ].map(_bool)
    decoys["observed_beat_all_decoys"] = (
        decoys["observed_cross_dock_completed"]
        & pd.to_numeric(decoys["iptm_decoys_ge_observed"], errors="coerce").eq(0)
    )
    observed = decoys.loc[decoys["observed_cross_dock_completed"]].copy()

    grouped = (
        decoys.groupby("candidate_id", sort=False)
        .agg(
            decoy_group_count=("decoy_kind", "count"),
            completed_decoy_count=("completed_decoy_count", "sum"),
            observed_decoy_group_count=("observed_cross_dock_completed", "sum"),
            observed_beat_all_decoy_count=("observed_beat_all_decoys", "sum"),
        )
        .reset_index()
    )

    if observed.empty:
        grouped["min_observed_iptm_minus_decoy_median"] = ""
        grouped["min_observed_iptm_minus_decoy_max"] = ""
    else:
        observed["observed_iptm"] = pd.to_numeric(
            observed["observed_iptm"],
            errors="coerce",
        )
        observed["decoy_iptm_max"] = pd.to_numeric(
            observed["decoy_iptm_max"],
            errors="coerce",
        )
        observed["observed_iptm_minus_decoy_median"] = pd.to_numeric(
            observed["observed_iptm_minus_decoy_median"],
            errors="coerce",
        )
        observed["observed_iptm_minus_decoy_max"] = (
            observed["observed_iptm"] - observed["decoy_iptm_max"]
        )
        margin = (
            observed.groupby("candidate_id", sort=False)
            .agg(
                min_observed_iptm_minus_decoy_median=(
                    "observed_iptm_minus_decoy_median",
                    "min",
                ),
                min_observed_iptm_minus_decoy_max=(
                    "observed_iptm_minus_decoy_max",
                    "min",
                ),
            )
            .reset_index()
        )
        grouped = grouped.merge(margin, on="candidate_id", how="left")

    for column in (
        "decoy_group_count",
        "completed_decoy_count",
        "observed_decoy_group_count",
        "observed_beat_all_decoy_count",
    ):
        grouped[column] = grouped[column].fillna(0).astype(int)

    grouped["boltz_decoy_signal"] = [
        _boltz_decoy_signal(row)
        for row in grouped.to_dict("records")
    ]
    return grouped


def _atlas_boltz_batches(decoys: pd.DataFrame) -> str:
    if "boltz_batch_label" in decoys:
        return _joined_unique_text(decoys["boltz_batch_label"])

    return ""


def _decoy_evidence_direction_fields(
    prefix: str,
    direction_decoys: pd.DataFrame,
) -> dict[str, float]:
    fields = {
        f"{prefix}_iptm": np.nan,
        f"{prefix}_decoy_iptm_median": np.nan,
        f"{prefix}_iptm_margin": np.nan,
        f"{prefix}_cdr3b_jaccard": np.nan,
    }
    if direction_decoys.empty:
        return fields

    observed = direction_decoys.loc[
        direction_decoys["observed_cross_dock_completed"]
    ]
    if observed.empty:
        return fields

    row = observed.iloc[0]
    fields.update(
        {
            f"{prefix}_iptm": row["observed_iptm"],
            f"{prefix}_decoy_iptm_median": row["decoy_iptm_median"],
            f"{prefix}_iptm_margin": row["observed_iptm_minus_decoy_median"],
            f"{prefix}_cdr3b_jaccard": row[
                "observed_cdr3b_peptide_position_jaccard_to_native_source"
            ],
        }
    )
    return fields


def _decoy_evidence_structure_rank(
    candidate: dict[str, object],
    candidate_decoys: pd.DataFrame,
) -> int:
    rank = pd.to_numeric(
        pd.Series([candidate.get("structure_selection_rank")]),
        errors="coerce",
    ).dropna()
    if len(rank):
        return int(rank.iloc[0])

    if "selection_rank" in candidate_decoys:
        decoy_rank = pd.to_numeric(
            candidate_decoys["selection_rank"],
            errors="coerce",
        ).dropna()
        if len(decoy_rank):
            return int(decoy_rank.min())

    return int(candidate["candidate_rank"])


def _structure_decoy_context_from_candidate_overlap(
    candidate_clinical_overlap: pd.DataFrame,
    boltz_decoy_null: pd.DataFrame,
) -> pd.DataFrame:
    if candidate_clinical_overlap.empty or boltz_decoy_null.empty:
        return pd.DataFrame(columns=STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS)

    decoy_summary = _summarize_boltz_decoy_null(boltz_decoy_null)
    rank_summary = (
        boltz_decoy_null.assign(
            selection_rank=lambda df: pd.to_numeric(
                df["selection_rank"],
                errors="coerce",
            )
        )
        .groupby("candidate_id", sort=False)
        .agg(structure_selection_rank=("selection_rank", "min"))
        .reset_index()
    )
    context = (
        candidate_clinical_overlap.merge(rank_summary, on="candidate_id", how="inner")
        .merge(decoy_summary, on="candidate_id", how="inner")
        .assign(
            native_pair_completed=lambda df: df["observed_decoy_group_count"].gt(0),
            cross_dock_completed_count=lambda df: df[
                "observed_decoy_group_count"
            ].astype(int),
        )
    )

    if context.empty:
        return pd.DataFrame(columns=STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS)

    return (
        context.loc[:, STRUCTURE_DECOY_CLINICAL_CONTEXT_COLUMNS]
        .sort_values("candidate_rank")
        .reset_index(drop=True)
    )


def _summarize_structure_decoys_by_clone(
    structure_decoy_clinical_context: pd.DataFrame,
) -> pd.DataFrame:
    if structure_decoy_clinical_context.empty:
        return pd.DataFrame(
            columns=(
                "ls_clone_id",
                "boltz_decoy_signal",
                "best_decoy_candidate_rank",
                "best_decoy_viral_antigen_species",
                "best_decoy_viral_epitope",
                *DECOY_CLONE_COUNT_COLUMNS,
            )
        )

    decoys = structure_decoy_clinical_context.copy()
    for column in (
        "observed_decoy_group_count",
        "observed_beat_all_decoy_count",
        "completed_decoy_count",
    ):
        decoys[column] = pd.to_numeric(decoys[column], errors="coerce").fillna(0)

    decoys = decoys.assign(
        _has_observed=lambda df: df["observed_decoy_group_count"].gt(0),
        _beats_all=lambda df: df["boltz_decoy_signal"].eq(
            "all_observed_beat_decoys"
        ),
        _decoys_only=lambda df: df["boltz_decoy_signal"].eq("decoys_only"),
        _decoy_signal_order=lambda df: (
            df["boltz_decoy_signal"].map(DECOY_SIGNAL_ORDER).fillna(99)
        ),
    )

    best = (
        decoys.sort_values(["_decoy_signal_order", "candidate_rank"])
        .groupby("ls_clone_id", sort=False)
        .head(1)
        .rename(
            columns={
                "candidate_rank": "best_decoy_candidate_rank",
                "viral_antigen_species": "best_decoy_viral_antigen_species",
                "viral_epitope": "best_decoy_viral_epitope",
            }
        )
        .set_index("ls_clone_id")
    )

    grouped = decoys.groupby("ls_clone_id", sort=False).agg(
        decoy_candidate_count=("candidate_id", "nunique"),
        observed_decoy_candidate_count=("_has_observed", "sum"),
        beat_all_decoy_candidate_count=("_beats_all", "sum"),
        decoys_only_candidate_count=("_decoys_only", "sum"),
        observed_decoy_group_count=("observed_decoy_group_count", "sum"),
        observed_beat_all_decoy_count=("observed_beat_all_decoy_count", "sum"),
        completed_decoy_count=("completed_decoy_count", "sum"),
    )
    grouped["boltz_decoy_signal"] = [
        _clone_decoy_signal(row) for row in grouped.to_dict("records")
    ]

    for column in (
        "best_decoy_candidate_rank",
        "best_decoy_viral_antigen_species",
        "best_decoy_viral_epitope",
    ):
        grouped[column] = best[column]

    return grouped.reset_index()


def _clone_decoy_signal(row: dict[str, object]) -> str:
    if int(row["beat_all_decoy_candidate_count"]) > 0:
        return "all_observed_beat_decoys"
    if int(row["observed_decoy_candidate_count"]) > 0:
        return "some_observed_decoy_ge"

    return "decoys_only"


def _prepare_recurrent_clinical_rows(
    recurrent_clonotypes: pd.DataFrame,
    ls_epitopes: pd.DataFrame,
) -> pd.DataFrame:
    hla_by_epitope = dict(zip(ls_epitopes["epitope_id"].map(_text), ls_epitopes["hla"]))
    rows = recurrent_clonotypes.copy()
    rows["ls_recurrent_id"] = [
        recurrent_clonotype_row_id(row) for row in rows.to_dict("records")
    ]
    rows["hla"] = rows["epitope_id"].map(hla_by_epitope).fillna("")

    return rows.loc[
        rows["cdr3b"].map(_text).ne("")
        & rows["hla"].map(_text).ne("")
    ].copy()


def _summarize_recurrent_neighbors(neighbors: pd.DataFrame) -> pd.DataFrame:
    if neighbors.empty:
        return pd.DataFrame(
            columns=[
                "ls_recurrent_id",
                "viral_neighbor_count",
                "exact_viral_cdr3b_reuse_count",
                "unique_viral_species",
                "nearest_cdr3b_edit_distance",
                "best_cdr3b_edit_similarity",
                "best_peptide_edit_similarity",
                "best_viral_antigen_species",
                "best_viral_epitope",
            ]
        )

    sorted_neighbors = neighbors.sort_values(
        ["ls_recurrent_id", "neighbor_rank", "viral_source_record"]
    )
    first = sorted_neighbors.drop_duplicates("ls_recurrent_id").set_index(
        "ls_recurrent_id"
    )
    grouped = neighbors.groupby("ls_recurrent_id", dropna=False).agg(
        viral_neighbor_count=("neighbor_id", "size"),
        exact_viral_cdr3b_reuse_count=("cdr3b_match", _sum_bool),
        unique_viral_species=("viral_antigen_species", "nunique"),
    )

    for column in (
        "cdr3b_edit_distance",
        "cdr3b_edit_similarity",
        "peptide_edit_similarity",
        "viral_antigen_species",
        "viral_epitope",
    ):
        grouped[column] = first[column]

    return (
        grouped.reset_index()
        .rename(
            columns={
                "cdr3b_edit_distance": "nearest_cdr3b_edit_distance",
                "cdr3b_edit_similarity": "best_cdr3b_edit_similarity",
                "peptide_edit_similarity": "best_peptide_edit_similarity",
                "viral_antigen_species": "best_viral_antigen_species",
                "viral_epitope": "best_viral_epitope",
            }
        )
    )


def _recurrent_feature_mask(df: pd.DataFrame, feature_id: str) -> pd.Series:
    if feature_id == "survivor_blood":
        return pd.to_numeric(df["survivor_blood_count"], errors="coerce").gt(0)
    if feature_id == "previvor_blood":
        return pd.to_numeric(df["previvor_blood_count"], errors="coerce").gt(0)
    if feature_id == "any_blood":
        return (
            pd.to_numeric(df["survivor_blood_count"], errors="coerce").fillna(0)
            + pd.to_numeric(df["previvor_blood_count"], errors="coerce").fillna(0)
        ).gt(0)
    if feature_id == "adca_or_ta":
        return (
            pd.to_numeric(df["tumor_adca_count"], errors="coerce").fillna(0)
            + pd.to_numeric(df["premalignant_ta_count"], errors="coerce").fillna(0)
        ).gt(0)
    if feature_id == "mmrd_crc":
        return pd.to_numeric(df["mmrd_crc_overlap_count"], errors="coerce").gt(0)
    if feature_id == "public":
        return df["is_public"].map(_bool)
    if feature_id == "dual_reactive":
        return df["is_dual_reactive"].map(_bool) | pd.to_numeric(
            df["dual_reactive_count"],
            errors="coerce",
        ).gt(0)
    if feature_id == "expanded":
        return df["expansion_category"].map(_text).ne("")

    raise ValueError(f"Unknown recurrent feature: {feature_id}")


def _recurrent_viral_neighbor_null_strata(df: pd.DataFrame) -> list[np.ndarray]:
    stratum_keys = pd.DataFrame(
        {
            "hla": df["hla"].map(_text),
            "cdr3b_length": df["cdr3b"].map(_text).str.len(),
            "is_public": df["is_public"].map(_bool),
        }
    )
    return [
        np.asarray(index, dtype=int)
        for _, index in stratum_keys.groupby(
            ["hla", "cdr3b_length", "is_public"],
            sort=True,
        ).indices.items()
    ]


def _permuted_feature_counts(
    observed_labels: np.ndarray,
    feature_masks: dict[str, np.ndarray],
    strata: list[np.ndarray],
    permutation_count: int,
    random_state: int,
) -> dict[str, np.ndarray]:
    rng = np.random.default_rng(random_state)
    counts = {
        feature_id: np.zeros(permutation_count, dtype=int)
        for feature_id in feature_masks
    }

    for permutation_index in range(permutation_count):
        permuted = observed_labels.copy()
        for stratum in strata:
            permuted[stratum] = rng.permutation(permuted[stratum])

        for feature_id, mask in feature_masks.items():
            counts[feature_id][permutation_index] = int((mask & permuted).sum())

    return counts


def _best_recurrent_viral_beta_group_row(group: pd.DataFrame) -> pd.Series:
    ranked = group.copy()
    ranked["_has_viral_neighbor"] = ranked["has_viral_neighbor"].map(_bool)
    ranked["_nearest"] = pd.to_numeric(
        ranked["nearest_cdr3b_edit_distance"],
        errors="coerce",
    ).fillna(np.inf)
    ranked["_cdr3b_similarity"] = pd.to_numeric(
        ranked["best_cdr3b_edit_similarity"],
        errors="coerce",
    ).fillna(-np.inf)
    ranked["_peptide_similarity"] = pd.to_numeric(
        ranked["best_peptide_edit_similarity"],
        errors="coerce",
    ).fillna(-np.inf)

    return ranked.sort_values(
        [
            "_has_viral_neighbor",
            "_nearest",
            "_cdr3b_similarity",
            "_peptide_similarity",
            "clonotype_id",
            "sample_id",
        ],
        ascending=[False, True, False, False, True, True],
    ).iloc[0]


def _recurrent_viral_beta_group_id(group_key: tuple[object, ...]) -> str:
    digest = hashlib.sha1(
        "|".join(_text(value) for value in group_key).encode()
    ).hexdigest()[:12]
    return f"ls_recurrent_beta_group:{digest}"


def _recurrent_viral_target_id(
    species: object,
    viral_epitope: object,
    ls_epitope: object,
) -> str:
    digest = hashlib.sha1(
        f"{_text(species)}|{_text(viral_epitope)}|{_text(ls_epitope)}".encode()
    ).hexdigest()[:12]
    return f"ls_recurrent_viral_target:{digest}"


def _viral_target_labels(neighbors: pd.DataFrame) -> pd.Series:
    return pd.Series(
        [
            _viral_target_label(species, epitope)
            for species, epitope in zip(
                neighbors["viral_antigen_species"],
                neighbors["viral_epitope"],
            )
        ],
        index=neighbors.index,
    )


def _viral_target_label(species: object, epitope: object) -> str:
    return f"{_text(species)} {_text(epitope)}".strip()


def _withhold_viral_species(neighbors: pd.DataFrame, species: str) -> pd.DataFrame:
    if not species or neighbors.empty:
        return neighbors.copy()

    return neighbors.loc[
        neighbors["viral_antigen_species"].map(_text).ne(species)
    ].copy()


def _withhold_viral_target(neighbors: pd.DataFrame, target: str) -> pd.DataFrame:
    if not target or neighbors.empty:
        return neighbors.copy()

    return neighbors.loc[_viral_target_labels(neighbors).ne(target)].copy()


def _filter_recurrent_neighbors_by_vdjdb_score(
    neighbors: pd.DataFrame,
    min_score: int,
) -> pd.DataFrame:
    if neighbors.empty or "viral_vdjdb_score" not in neighbors.columns:
        return neighbors.copy()

    scores = pd.to_numeric(neighbors["viral_vdjdb_score"], errors="coerce")
    return neighbors.loc[scores.ge(min_score)].copy()


def _unique_neighbor_species(neighbors: pd.DataFrame) -> tuple[str, ...]:
    if neighbors.empty or "viral_antigen_species" not in neighbors.columns:
        return ()

    species = neighbors["viral_antigen_species"].map(_text)
    return tuple(sorted(species.loc[species.ne("")].unique()))


def _unique_neighbor_targets(neighbors: pd.DataFrame) -> tuple[str, ...]:
    if (
        neighbors.empty
        or "viral_antigen_species" not in neighbors.columns
        or "viral_epitope" not in neighbors.columns
    ):
        return ()

    targets = _viral_target_labels(neighbors)
    return tuple(sorted(targets.loc[targets.ne("")].unique()))


def _unique_epitopes(beta_groups: pd.DataFrame) -> tuple[str, ...]:
    if beta_groups.empty or "epitope_id" not in beta_groups.columns:
        return ()

    epitopes = beta_groups["epitope_id"].map(_text)
    return tuple(sorted(epitopes.loc[epitopes.ne("")].unique()))


def _ranked_viral_neighbor_samples(
    recurrent_viral_clinical_summary: pd.DataFrame,
    max_samples: int | None,
) -> tuple[str, ...]:
    if (
        recurrent_viral_clinical_summary.empty
        or "sample_id" not in recurrent_viral_clinical_summary.columns
        or "has_viral_neighbor" not in recurrent_viral_clinical_summary.columns
    ):
        return ()

    has_neighbor = recurrent_viral_clinical_summary["has_viral_neighbor"].map(_bool)
    sample_counts = (
        recurrent_viral_clinical_summary.loc[has_neighbor, "sample_id"]
        .map(_text)
        .loc[lambda series: series.ne("")]
        .value_counts(sort=False)
        .rename("row_count")
        .rename_axis("sample_id")
        .reset_index()
        .sort_values(
            ["row_count", "sample_id"],
            ascending=[False, True],
        )
    )
    samples = tuple(sample_counts["sample_id"])
    if max_samples is None:
        return samples
    return samples[:max_samples]


def _ranked_viral_neighbor_targets(
    recurrent_viral_neighbors: pd.DataFrame,
    max_targets: int | None,
) -> tuple[str, ...]:
    if (
        recurrent_viral_neighbors.empty
        or "viral_antigen_species" not in recurrent_viral_neighbors.columns
        or "viral_epitope" not in recurrent_viral_neighbors.columns
    ):
        return ()

    data = recurrent_viral_neighbors.assign(
        _viral_target=_viral_target_labels(recurrent_viral_neighbors)
    )
    data = data.loc[data["_viral_target"].ne("")]
    if data.empty:
        return ()

    target_counts = (
        data.groupby("_viral_target", dropna=False)
        .size()
        .reset_index(name="neighbor_count")
        .sort_values(
            ["neighbor_count", "_viral_target"],
            ascending=[False, True],
        )
    )
    targets = tuple(target_counts["_viral_target"])
    if max_targets is None:
        return targets
    return targets[:max_targets]


def _withhold_ls_epitope(beta_groups: pd.DataFrame, epitope: str) -> pd.DataFrame:
    if not epitope or beta_groups.empty:
        return beta_groups.copy()

    return beta_groups.loc[beta_groups["epitope_id"].map(_text).ne(epitope)].copy()


def _withhold_sample(
    recurrent_viral_clinical_summary: pd.DataFrame,
    sample_id: str,
) -> pd.DataFrame:
    if not sample_id or recurrent_viral_clinical_summary.empty:
        return recurrent_viral_clinical_summary.copy()

    return recurrent_viral_clinical_summary.loc[
        recurrent_viral_clinical_summary["sample_id"].map(_text).ne(sample_id)
    ].copy()


def _summarize_recurrent_beta_neighbors(
    neighbors: pd.DataFrame,
) -> pd.DataFrame:
    columns = [
        "beta_group_id",
        "viral_neighbor_count",
        "exact_viral_cdr3b_reuse_count",
        "unique_viral_species",
        "nearest_cdr3b_edit_distance",
        "best_cdr3b_edit_similarity",
        "best_peptide_edit_similarity",
        "best_viral_antigen_species",
        "best_viral_epitope",
    ]
    if neighbors.empty:
        return pd.DataFrame(columns=columns)

    data = neighbors.copy()
    data["beta_group_id"] = [
        _recurrent_viral_beta_group_id(
            (
                row["ls_epitope"],
                row["ls_hla"],
                row["ls_cdr3b"],
                row["ls_trbv"],
                row["ls_trbj"],
            )
        )
        for row in data.to_dict("records")
    ]
    data = data.drop_duplicates(["beta_group_id", "viral_source_record"])
    sorted_neighbors = data.sort_values(
        ["beta_group_id", "neighbor_rank", "viral_source_record"]
    )
    first = sorted_neighbors.drop_duplicates("beta_group_id").set_index(
        "beta_group_id"
    )
    grouped = data.groupby("beta_group_id", dropna=False).agg(
        viral_neighbor_count=("neighbor_id", "size"),
        exact_viral_cdr3b_reuse_count=("cdr3b_match", _sum_bool),
        unique_viral_species=("viral_antigen_species", "nunique"),
    )

    for column in (
        "cdr3b_edit_distance",
        "cdr3b_edit_similarity",
        "peptide_edit_similarity",
        "viral_antigen_species",
        "viral_epitope",
    ):
        grouped[column] = first[column]

    return grouped.reset_index().rename(
        columns={
            "cdr3b_edit_distance": "nearest_cdr3b_edit_distance",
            "cdr3b_edit_similarity": "best_cdr3b_edit_similarity",
            "peptide_edit_similarity": "best_peptide_edit_similarity",
            "viral_antigen_species": "best_viral_antigen_species",
            "viral_epitope": "best_viral_epitope",
        }
    )


def _relabel_recurrent_viral_beta_groups(
    beta_group_summary: pd.DataFrame,
    recurrent_viral_neighbors: pd.DataFrame,
) -> pd.DataFrame:
    summary = beta_group_summary.copy()
    neighbor_summary = _summarize_recurrent_beta_neighbors(recurrent_viral_neighbors)
    neighbor_columns = [
        column
        for column in RECURRENT_VIRAL_BETA_GROUP_COLUMNS
        if column not in summary.columns
    ]
    for column in neighbor_columns:
        summary[column] = ""

    viral_columns = [
        "viral_neighbor_count",
        "exact_viral_cdr3b_reuse_count",
        "has_exact_viral_cdr3b_reuse",
        "unique_viral_species",
        "nearest_cdr3b_edit_distance",
        "best_cdr3b_edit_similarity",
        "best_peptide_edit_similarity",
        "best_viral_antigen_species",
        "best_viral_epitope",
    ]
    summary = summary.drop(columns=viral_columns, errors="ignore")
    if not neighbor_summary.empty:
        summary = summary.merge(neighbor_summary, on="beta_group_id", how="left")

    for column in (
        "viral_neighbor_count",
        "exact_viral_cdr3b_reuse_count",
        "unique_viral_species",
    ):
        summary[column] = pd.to_numeric(
            summary[column],
            errors="coerce",
        ).fillna(0).astype(int)

    for column in (
        "nearest_cdr3b_edit_distance",
        "best_cdr3b_edit_similarity",
        "best_peptide_edit_similarity",
        "best_viral_antigen_species",
        "best_viral_epitope",
    ):
        summary[column] = summary[column].fillna("")

    summary["has_viral_neighbor"] = summary["viral_neighbor_count"].gt(0)
    summary["has_exact_viral_cdr3b_reuse"] = summary[
        "exact_viral_cdr3b_reuse_count"
    ].gt(0)

    return summary.loc[:, RECURRENT_VIRAL_BETA_GROUP_COLUMNS]


def _nonempty_nunique(series: pd.Series) -> int:
    values = series.map(_text)
    return int(values.loc[values.ne("")].nunique())


def _joined_unique_text(series: pd.Series) -> str:
    return ";".join(sorted(set(series.map(_text).loc[lambda values: values.ne("")])))


def _top_text_count(series: pd.Series) -> tuple[str, int]:
    values = series.map(_text)
    counts = values.loc[values.ne("")].value_counts(sort=False)
    if counts.empty:
        return "", 0

    top_count = int(counts.max())
    top_value = min(counts.loc[counts.eq(top_count)].index)
    return top_value, top_count


def _max_int(df: pd.DataFrame, column: str) -> int:
    return int(pd.to_numeric(df[column], errors="coerce").fillna(0).max())


def _max_float(df: pd.DataFrame, column: str) -> float:
    return float(pd.to_numeric(df[column], errors="coerce").fillna(0).max())


def _min_float(df: pd.DataFrame, column: str) -> float:
    return float(pd.to_numeric(df[column], errors="coerce").min())


def _median_float(df: pd.DataFrame, column: str) -> float:
    return float(pd.to_numeric(df[column], errors="coerce").median())


def _binary_feature_enrichment_stats(
    foreground_positive: int,
    foreground_total: int,
    background_positive: int,
    background_total: int,
) -> dict[str, float]:
    odds_ratio = float("nan")
    p_value = float("nan")
    if foreground_total and background_total:
        result = fisher_exact(
            [
                [foreground_positive, foreground_total - foreground_positive],
                [background_positive, background_total - background_positive],
            ],
            alternative="two-sided",
        )
        odds_ratio = float(result.statistic)
        p_value = float(result.pvalue)

    return {"odds_ratio": odds_ratio, "fisher_p": p_value}


def _clinical_source_counts(df: pd.DataFrame) -> dict[str, int]:
    survivor = _sum_int(df, "survivor_blood_count")
    previvor = _sum_int(df, "previvor_blood_count")
    tumor = _sum_int(df, "tumor_adca_count")
    premalignant = _sum_int(df, "premalignant_ta_count")
    blood = survivor + previvor
    tissue = tumor + premalignant

    return {
        "survivor_blood_count_sum": survivor,
        "previvor_blood_count_sum": previvor,
        "blood_count_sum": blood,
        "tumor_adca_count_sum": tumor,
        "premalignant_ta_count_sum": premalignant,
        "tissue_count_sum": tissue,
        "total_overlap_count": blood + tissue,
    }


def _clinical_source_enrichment_stats(
    counts: dict[str, int],
    background: dict[str, int],
) -> dict[str, float]:
    blood = counts["blood_count_sum"]
    tissue = counts["tissue_count_sum"]
    total = counts["total_overlap_count"]
    background_blood = background["blood_count_sum"]
    background_tissue = background["tissue_count_sum"]
    background_total = background["total_overlap_count"]

    odds_ratio = float("nan")
    p_value = float("nan")
    if total > 0 and background_total > 0:
        result = fisher_exact(
            [
                [blood, tissue],
                [background_blood, background_tissue],
            ],
            alternative="two-sided",
        )
        odds_ratio = float(result.statistic)
        p_value = float(result.pvalue)

    return {
        "blood_fraction": blood / total if total else float("nan"),
        "recurrent_background_blood_fraction": (
            background_blood / background_total
            if background_total
            else float("nan")
        ),
        "odds_ratio_vs_recurrent": odds_ratio,
        "fisher_p_vs_recurrent": p_value,
    }


def _clinical_group_size(df: pd.DataFrame) -> int:
    if "ls_clone_id" in df.columns:
        return int(df["ls_clone_id"].nunique())
    if "clonotype_id" in df.columns:
        return int(df["clonotype_id"].nunique())

    return len(df)


def _sum_int(df: pd.DataFrame, column: str) -> int:
    return int(pd.to_numeric(df[column], errors="coerce").fillna(0).sum())


def _sum_bool(series: pd.Series) -> int:
    return int(series.map(_bool).sum())


def _boltz_decoy_signal(row: dict[str, object]) -> str:
    observed = int(row["observed_decoy_group_count"])
    if observed == 0:
        return "decoys_only"
    if int(row["observed_beat_all_decoy_count"]) == observed:
        return "all_observed_beat_decoys"

    return "some_observed_decoy_ge"


def _ranked_candidates(candidate_shortlist: pd.DataFrame) -> pd.DataFrame:
    ranked = candidate_shortlist.copy().reset_index(drop=True)
    ranked.insert(0, "candidate_rank", range(1, len(ranked) + 1))
    return ranked


def _native_structure_clinical_metrics(
    pair_geometry: pd.DataFrame,
    contact_overlap: pd.DataFrame,
) -> pd.DataFrame:
    if pair_geometry.empty:
        return pd.DataFrame(columns=STRUCTURE_CLINICAL_NATIVE_COLUMNS)

    native = (
        pair_geometry.rename(
            columns={
                "selection_rank": "structure_selection_rank",
                "peptide_ca_rmsd": "native_peptide_ca_rmsd",
                "cdr3a_centroid_distance": "native_cdr3a_centroid_distance",
                "cdr3b_centroid_distance": "native_cdr3b_centroid_distance",
            }
        )
        .assign(native_pair_completed=True)
        .loc[
            :,
            [
                "candidate_id",
                "structure_selection_rank",
                "native_pair_completed",
                "native_peptide_ca_rmsd",
                "native_cdr3a_centroid_distance",
                "native_cdr3b_centroid_distance",
            ],
        ]
    )
    if contact_overlap.empty:
        native["native_cdr3b_peptide_position_jaccard"] = ""
        native["native_any_cdr3_peptide_position_jaccard"] = ""
        return native.loc[:, STRUCTURE_CLINICAL_NATIVE_COLUMNS]

    overlap = contact_overlap.rename(
        columns={
            "cdr3b_peptide_position_jaccard": (
                "native_cdr3b_peptide_position_jaccard"
            ),
            "any_cdr3_peptide_position_jaccard": (
                "native_any_cdr3_peptide_position_jaccard"
            ),
        }
    ).loc[
        :,
        [
            "candidate_id",
            "native_cdr3b_peptide_position_jaccard",
            "native_any_cdr3_peptide_position_jaccard",
        ],
    ]
    return native.merge(overlap, on="candidate_id", how="left").loc[
        :,
        STRUCTURE_CLINICAL_NATIVE_COLUMNS,
    ]


def _cross_dock_structure_clinical_metrics(
    cross_dock_contact_summary: pd.DataFrame,
) -> pd.DataFrame:
    if cross_dock_contact_summary.empty:
        return pd.DataFrame(columns=STRUCTURE_CLINICAL_CROSS_DOCK_COLUMNS)

    rows = []
    for candidate_id, group in cross_dock_contact_summary.groupby(
        "candidate_id",
        sort=False,
    ):
        row = {
            "candidate_id": candidate_id,
            "cross_dock_completed_count": group["structure_context"].nunique(),
        }
        group_by_context = {
            str(cross_dock["structure_context"]): cross_dock
            for cross_dock in group.to_dict("records")
        }
        for context, prefix in CROSS_DOCK_CONTEXTS.items():
            cross_dock = group_by_context.get(context)
            if cross_dock is None:
                continue

            for metric in CROSS_DOCK_METRICS:
                row[f"{prefix}_{metric}"] = cross_dock[metric]
        rows.append(row)

    return (
        pd.DataFrame(rows)
        .reindex(columns=STRUCTURE_CLINICAL_CROSS_DOCK_COLUMNS, fill_value="")
        .reset_index(drop=True)
    )


def _validated_clinical_context(validated_tcrs: pd.DataFrame) -> pd.DataFrame:
    if validated_tcrs.empty:
        return pd.DataFrame(
            columns=(
                "ls_clone_id",
                "ls_epitope",
                "ls_hla",
                *CLINICAL_FIELDS,
            )
        )

    rows = []
    for row in validated_tcrs.to_dict("records"):
        rows.append(
            {
                "ls_clone_id": _validated_clone_id(row),
                "ls_epitope": row["epitope_id"],
                "ls_hla": row["hla"],
                "survivor_blood_count": int(row["survivor_blood_count"]),
                "previvor_blood_count": int(row["previvor_blood_count"]),
                "tumor_adca_count": int(row["tumor_adca_count"]),
                "premalignant_ta_count": int(row["premalignant_ta_count"]),
                "mmrd_crc_associated": _bool(row["mmrd_crc_associated"]),
                "is_public": _bool(row["is_public"]),
                "is_dual_reactive": _bool(row["is_dual_reactive"]),
                "expansion_category": _text(row["expansion_category"]),
            }
        )

    return pd.DataFrame(rows)


def _validated_clone_id(row: dict[str, object]) -> str:
    selected_tcr = _text(row.get("selected_tcr")).replace(" ", "_")
    if selected_tcr:
        return f"duzagac_2026:{selected_tcr}"

    return f"duzagac_2026:{_text(row['epitope_id'])}_{_text(row['clone_label'])}"


def _bool(value: object) -> bool:
    if pd.isna(value):
        return False
    if isinstance(value, bool):
        return value

    return str(value).strip().lower() in {"1", "true", "yes"}


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
