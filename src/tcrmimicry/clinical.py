"""Clinical-context joins for LS-vs-viral mimicry candidates."""

from __future__ import annotations

import pandas as pd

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


def _ranked_candidates(candidate_shortlist: pd.DataFrame) -> pd.DataFrame:
    ranked = candidate_shortlist.copy().reset_index(drop=True)
    ranked.insert(0, "candidate_rank", range(1, len(ranked) + 1))
    return ranked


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
