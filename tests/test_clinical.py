import pandas as pd

from tcrmimicry.clinical import (
    CANDIDATE_CLINICAL_OVERLAP_COLUMNS,
    CLINICAL_CLONE_SUMMARY_COLUMNS,
    CLINICAL_GROUP_SUMMARY_COLUMNS,
    build_candidate_clinical_overlap,
    build_clinical_clone_summary,
    build_clinical_overlap_report,
    summarize_clinical_groups,
)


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
