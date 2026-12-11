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

RESPONSE_DATASET_TRIAGE_COLUMNS = (
    "priority_rank",
    "priority_score",
    "analysis_track",
    "dataset_id",
    "short_name",
    "setting",
    "therapy_or_context",
    "sample_type",
    "sample_count",
    "donor_count",
    "has_prepost",
    "has_outcome",
    "has_hla",
    "has_antigen_specificity",
    "has_paired_alpha_beta",
    "has_deep_denominator",
    "has_clone_timecourse",
    "access_status",
    "priority_grade",
    "verdict",
    "next_action",
    "rationale",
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
    "public_partial": 3,
    "controlled": 4,
    "on_request": 5,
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


def build_response_dataset_triage(
    icb_datasets: pd.DataFrame,
    vaccine_datasets: pd.DataFrame,
    followup_datasets: pd.DataFrame,
) -> pd.DataFrame:
    """Build one decision table for response-linked mimicry datasets."""
    rows = [
        *_response_rows_from_icb(icb_datasets),
        *_response_rows_from_vaccine(vaccine_datasets),
        *_response_rows_from_followup(followup_datasets),
    ]
    if not rows:
        return pd.DataFrame(columns=RESPONSE_DATASET_TRIAGE_COLUMNS)

    triage = pd.DataFrame(rows)
    for column in RESPONSE_DATASET_TRIAGE_COLUMNS:
        if column not in triage:
            triage[column] = ""

    for column in (
        "analysis_track",
        "dataset_id",
        "short_name",
        "setting",
        "therapy_or_context",
        "sample_type",
        "access_status",
        "priority_grade",
        "verdict",
        "next_action",
        "rationale",
    ):
        triage[column] = triage[column].fillna("").astype(str).str.strip()
    for column in (
        "has_prepost",
        "has_outcome",
        "has_hla",
        "has_antigen_specificity",
        "has_paired_alpha_beta",
        "has_deep_denominator",
        "has_clone_timecourse",
    ):
        triage[column] = triage[column].map(_bool)
    for column in ("sample_count", "donor_count"):
        triage[column] = pd.to_numeric(triage[column], errors="coerce").fillna(0).astype(int)

    triage = triage.loc[triage["dataset_id"].ne("")].copy()
    if triage.empty:
        return pd.DataFrame(columns=RESPONSE_DATASET_TRIAGE_COLUMNS)

    triage["priority_score"] = _response_dataset_priority_score(triage)
    triage["verdict"] = [_response_dataset_verdict(row) for row in triage.to_dict("records")]
    triage = (
        triage.assign(
            _grade_order=lambda df: df["priority_grade"]
            .map(_PRIORITY_GRADE_ORDER)
            .fillna(99),
        )
        .sort_values(
            ["priority_score", "_grade_order", "sample_count", "dataset_id"],
            ascending=[False, True, False, True],
        )
        .reset_index(drop=True)
    )
    triage["priority_rank"] = range(1, len(triage) + 1)
    return triage.loc[:, RESPONSE_DATASET_TRIAGE_COLUMNS]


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


def _response_dataset_priority_score(datasets: pd.DataFrame) -> pd.Series:
    score = pd.Series(0, index=datasets.index, dtype=int)
    score += datasets["has_prepost"].astype(int) * 6
    score += datasets["has_outcome"].astype(int) * 6
    score += datasets["has_antigen_specificity"].astype(int) * 5
    score += datasets["has_deep_denominator"].astype(int) * 4
    score += datasets["has_hla"].astype(int) * 4
    score += datasets["has_paired_alpha_beta"].astype(int) * 3
    score += datasets["has_clone_timecourse"].astype(int) * 3
    score += datasets["access_status"].isin(["public", "public_check"]).astype(int) * 2
    score += datasets["access_status"].eq("supplement_public").astype(int)
    score -= datasets["access_status"].isin(["controlled", "on_request"]).astype(int) * 4
    score -= datasets["priority_grade"].eq("blocked").astype(int) * 100
    return score


def _response_rows_from_icb(datasets: pd.DataFrame) -> list[dict[str, object]]:
    if datasets.empty:
        return []

    rows = []
    for row in datasets.to_dict("records"):
        has_mana = _bool(row.get("has_mana_specificity", False))
        has_viral = _bool(row.get("has_viral_specificity", False))
        rows.append(
            {
                "analysis_track": "icb",
                "dataset_id": _text(row.get("study_id", "")),
                "short_name": _text(row.get("short_name", "")),
                "setting": _text(row.get("cancer_type", "")),
                "therapy_or_context": _text(row.get("therapy", "")),
                "sample_type": "tumour scRNA/scTCR",
                "sample_count": _int(row.get("cd8_cell_count", 0)),
                "donor_count": _int(row.get("patient_count", 0)),
                "has_prepost": False,
                "has_outcome": _bool(row.get("has_tumor_response", False)),
                "has_hla": False,
                "has_antigen_specificity": has_mana or has_viral,
                "has_paired_alpha_beta": _bool(row.get("paired_alpha_beta", False)),
                "has_deep_denominator": False,
                "has_clone_timecourse": False,
                "access_status": _text(row.get("access_status", "")),
                "priority_grade": _text(row.get("priority_grade", "")),
                "next_action": _text(row.get("next_action", "")),
                "rationale": _text(row.get("rationale", "")),
            }
        )
    return rows


def _response_rows_from_vaccine(datasets: pd.DataFrame) -> list[dict[str, object]]:
    if datasets.empty:
        return []

    rows = []
    for row in datasets.to_dict("records"):
        has_pre = _bool(row.get("has_pre_vaccine_tcr", False))
        has_post = _bool(row.get("has_post_vaccine_tcr", False))
        assay = _text(row.get("tcr_assay", ""))
        rows.append(
            {
                "analysis_track": "vaccine",
                "dataset_id": _text(row.get("study_id", "")),
                "short_name": _text(row.get("short_name", "")),
                "setting": _text(row.get("cancer_type", "")),
                "therapy_or_context": _text(row.get("vaccine_platform", "")),
                "sample_type": assay,
                "sample_count": _int(row.get("patient_count", 0)),
                "donor_count": _int(row.get("patient_count", 0)),
                "has_prepost": has_pre and has_post,
                "has_outcome": bool(_text(row.get("clinical_endpoint", ""))),
                "has_hla": _bool(row.get("hla_available", False)),
                "has_antigen_specificity": _bool(row.get("has_peptide_clone_map", False)),
                "has_paired_alpha_beta": _bool(row.get("has_paired_alpha_beta", False)),
                "has_deep_denominator": "bulk" in assay.lower(),
                "has_clone_timecourse": _bool(row.get("clone_timecourse", False)),
                "access_status": _text(row.get("access_status", "")),
                "priority_grade": _text(row.get("priority_grade", "")),
                "next_action": _text(row.get("next_action", "")),
                "rationale": _text(row.get("rationale", "")),
            }
        )
    return rows


def _response_rows_from_followup(datasets: pd.DataFrame) -> list[dict[str, object]]:
    if datasets.empty:
        return []

    rows = []
    for row in datasets.to_dict("records"):
        assay = _text(row.get("assay", ""))
        rows.append(
            {
                "analysis_track": "ls_followup",
                "dataset_id": _text(row.get("dataset_id", "")),
                "short_name": _text(row.get("short_name", "")),
                "setting": _text(row.get("disease_context", "")),
                "therapy_or_context": _text(row.get("clinical_endpoint", "")),
                "sample_type": f"{assay}; {_text(row.get('sample_context', ''))}".strip("; "),
                "sample_count": _int(row.get("sample_count", 0)),
                "donor_count": _int(row.get("donor_count", 0)),
                "has_prepost": False,
                "has_outcome": _has_response_endpoint(row.get("clinical_endpoint", "")),
                "has_hla": _bool(row.get("hla_available", False)),
                "has_antigen_specificity": _bool(row.get("antigen_specific", False)),
                "has_paired_alpha_beta": _bool(row.get("paired_alpha_beta", False)),
                "has_deep_denominator": "bulk" in assay.lower(),
                "has_clone_timecourse": False,
                "access_status": _text(row.get("access_status", "")),
                "priority_grade": _text(row.get("priority_grade", "")),
                "next_action": _text(row.get("next_action", "")),
                "rationale": _text(row.get("rationale", "")),
            }
        )
    return rows


def _response_dataset_verdict(row: dict[str, object]) -> str:
    has_prepost = _bool(row.get("has_prepost"))
    has_outcome = _bool(row.get("has_outcome"))
    has_antigen = _bool(row.get("has_antigen_specificity"))

    if _text(row.get("priority_grade", "")) == "blocked":
        return "blocked"
    if (
        has_prepost
        and has_outcome
        and has_antigen
        and _bool(row.get("has_deep_denominator"))
        and row.get("access_status") not in {"controlled", "on_request"}
    ):
        return "best_prepost_antigen_test"
    if has_prepost and has_outcome and has_antigen:
        return "controlled_prepost_antigen_test"
    if has_prepost and has_outcome and _bool(row.get("has_deep_denominator")):
        return "beta_only_prepost_context"
    if has_outcome and has_antigen:
        return "antigen_labelled_response_context"
    if has_antigen:
        return "mechanistic_specificity_context"
    if _bool(row.get("has_deep_denominator")):
        return "deep_background_context"
    return "low_priority_context"


def _has_response_endpoint(value: object) -> bool:
    text = _text(value).lower()
    return any(token in text for token in ("response", "survival")) and "no " not in text


def _int(value: object) -> int:
    if not _text(value):
        return 0
    return int(float(value))


def _text(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()


def _bool(value: object) -> bool:
    return str(value).strip().lower() in {"1", "true", "t", "yes", "y"}
