"""Public dataset triage for viral mimicry analyses."""

from __future__ import annotations

import pandas as pd

FOLLOWUP_DATASET_COLUMNS = (
    "dataset_id",
    "short_name",
    "disease_context",
    "assay",
    "sample_context",
    "sample_count",
    "donor_count",
    "paired_alpha_beta",
    "hla_available",
    "antigen_specific",
    "tumor_tissue",
    "ls_status_available",
    "clinical_endpoint",
    "access_route",
    "source_accession",
    "access_status",
    "priority_grade",
    "next_action",
    "rationale",
)

FOLLOWUP_DATASET_TRIAGE_COLUMNS = (
    "priority_rank",
    "priority_score",
    *FOLLOWUP_DATASET_COLUMNS,
)

VACCINE_TCR_DATASET_COLUMNS = (
    "study_id",
    "short_name",
    "year",
    "cancer_type",
    "vaccine_platform",
    "patient_count",
    "tcr_assay",
    "has_pre_vaccine_tcr",
    "has_post_vaccine_tcr",
    "has_paired_alpha_beta",
    "has_peptide_clone_map",
    "hla_available",
    "clone_timecourse",
    "clinical_endpoint",
    "source_id",
    "trial_id",
    "data_accession",
    "access_status",
    "priority_grade",
    "next_action",
    "rationale",
)

VACCINE_TCR_DATASET_TRIAGE_COLUMNS = (
    "priority_rank",
    "priority_score",
    *VACCINE_TCR_DATASET_COLUMNS,
)

_PRIORITY_GRADE_ORDER = {
    "A": 0,
    "B": 1,
    "C": 2,
    "blocked": 3,
}


_FOLLOWUP_ACCESS_ORDER = {
    "public_check": 0,
    "needs_discovery": 1,
    "done": 2,
    "unreleased": 3,
    "controlled": 4,
}


_VACCINE_ACCESS_ORDER = {
    "public": 0,
    "supplement_public": 1,
    "public_check": 2,
    "controlled": 3,
    "on_request": 4,
}


def build_followup_dataset_triage(datasets: pd.DataFrame) -> pd.DataFrame:
    """Rank follow-up datasets by immediate LS mimicry utility."""
    if datasets.empty:
        return pd.DataFrame(columns=FOLLOWUP_DATASET_TRIAGE_COLUMNS)

    triage = datasets.copy()
    for column in FOLLOWUP_DATASET_COLUMNS:
        if column not in triage:
            triage[column] = ""
    for column in (
        "dataset_id",
        "short_name",
        "disease_context",
        "assay",
        "sample_context",
        "clinical_endpoint",
        "access_route",
        "source_accession",
        "access_status",
        "priority_grade",
        "next_action",
        "rationale",
    ):
        triage[column] = triage[column].fillna("").astype(str).str.strip()
    for column in (
        "paired_alpha_beta",
        "hla_available",
        "antigen_specific",
        "tumor_tissue",
        "ls_status_available",
    ):
        triage[column] = triage[column].map(_bool)
    for column in ("sample_count", "donor_count"):
        triage[column] = pd.to_numeric(triage[column], errors="coerce").fillna(0).astype(int)

    triage = triage.loc[triage["dataset_id"].ne("")].copy()
    if triage.empty:
        return pd.DataFrame(columns=FOLLOWUP_DATASET_TRIAGE_COLUMNS)

    triage["priority_score"] = _followup_dataset_priority_score(triage)
    triage = (
        triage.assign(
            _grade_order=lambda df: df["priority_grade"]
            .map(_PRIORITY_GRADE_ORDER)
            .fillna(99),
            _access_order=lambda df: df["access_status"]
            .map(_FOLLOWUP_ACCESS_ORDER)
            .fillna(99),
        )
        .sort_values(
            [
                "_grade_order",
                "priority_score",
                "_access_order",
                "sample_count",
                "dataset_id",
            ],
            ascending=[True, False, True, False, True],
        )
        .reset_index(drop=True)
    )
    triage["priority_rank"] = range(1, len(triage) + 1)
    return triage.loc[:, FOLLOWUP_DATASET_TRIAGE_COLUMNS]


def build_vaccine_tcr_dataset_triage(datasets: pd.DataFrame) -> pd.DataFrame:
    """Rank cancer-vaccine datasets by pre/post TCR mimicry utility."""
    if datasets.empty:
        return pd.DataFrame(columns=VACCINE_TCR_DATASET_TRIAGE_COLUMNS)

    triage = datasets.copy()
    for column in VACCINE_TCR_DATASET_COLUMNS:
        if column not in triage:
            triage[column] = ""
    for column in (
        "study_id",
        "short_name",
        "cancer_type",
        "vaccine_platform",
        "tcr_assay",
        "clinical_endpoint",
        "source_id",
        "trial_id",
        "data_accession",
        "access_status",
        "priority_grade",
        "next_action",
        "rationale",
    ):
        triage[column] = triage[column].fillna("").astype(str).str.strip()
    for column in (
        "has_pre_vaccine_tcr",
        "has_post_vaccine_tcr",
        "has_paired_alpha_beta",
        "has_peptide_clone_map",
        "hla_available",
        "clone_timecourse",
    ):
        triage[column] = triage[column].map(_bool)
    for column in ("year", "patient_count"):
        triage[column] = pd.to_numeric(triage[column], errors="coerce").fillna(0).astype(int)

    triage = triage.loc[triage["study_id"].ne("")].copy()
    if triage.empty:
        return pd.DataFrame(columns=VACCINE_TCR_DATASET_TRIAGE_COLUMNS)

    triage["priority_score"] = _vaccine_tcr_dataset_priority_score(triage)
    triage = (
        triage.assign(
            _grade_order=lambda df: df["priority_grade"]
            .map(_PRIORITY_GRADE_ORDER)
            .fillna(99),
            _access_order=lambda df: df["access_status"]
            .map(_VACCINE_ACCESS_ORDER)
            .fillna(99),
        )
        .sort_values(
            [
                "_grade_order",
                "priority_score",
                "_access_order",
                "patient_count",
                "study_id",
            ],
            ascending=[True, False, True, False, True],
        )
        .reset_index(drop=True)
    )
    triage["priority_rank"] = range(1, len(triage) + 1)
    return triage.loc[:, VACCINE_TCR_DATASET_TRIAGE_COLUMNS]


def _followup_dataset_priority_score(datasets: pd.DataFrame) -> pd.Series:
    score = pd.Series(0, index=datasets.index, dtype=int)
    score += datasets["paired_alpha_beta"].astype(int) * 5
    score += datasets["antigen_specific"].astype(int) * 5
    score += datasets["tumor_tissue"].astype(int) * 4
    score += datasets["hla_available"].astype(int) * 3
    score += datasets["ls_status_available"].astype(int) * 2
    score += datasets["access_status"].eq("public_check").astype(int) * 2
    score += datasets["access_status"].eq("needs_discovery").astype(int)
    score -= datasets["access_status"].eq("unreleased").astype(int) * 4
    score -= datasets["priority_grade"].eq("blocked").astype(int) * 100
    return score


def _vaccine_tcr_dataset_priority_score(datasets: pd.DataFrame) -> pd.Series:
    score = pd.Series(0, index=datasets.index, dtype=int)
    score += datasets["has_pre_vaccine_tcr"].astype(int) * 6
    score += datasets["has_post_vaccine_tcr"].astype(int) * 6
    score += datasets["has_peptide_clone_map"].astype(int) * 6
    score += datasets["has_paired_alpha_beta"].astype(int) * 4
    score += datasets["hla_available"].astype(int) * 3
    score += datasets["clone_timecourse"].astype(int) * 3
    score += datasets["clinical_endpoint"].ne("").astype(int) * 2
    score += datasets["access_status"].eq("public").astype(int) * 3
    score += datasets["access_status"].eq("supplement_public").astype(int) * 2
    score += datasets["access_status"].eq("public_check").astype(int)
    score -= datasets["access_status"].eq("on_request").astype(int) * 3
    score -= datasets["priority_grade"].eq("blocked").astype(int) * 100
    return score


def _bool(value: object) -> bool:
    return str(value).strip().lower() in {"1", "true", "t", "yes", "y"}
