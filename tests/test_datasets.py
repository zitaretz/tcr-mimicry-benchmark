from __future__ import annotations

import pandas as pd

from tcrmimicry.datasets import (
    FOLLOWUP_DATASET_TRIAGE_COLUMNS,
    RESPONSE_DATASET_TRIAGE_COLUMNS,
    VACCINE_TCR_DATASET_TRIAGE_COLUMNS,
    build_followup_dataset_triage,
    build_response_dataset_triage,
    build_vaccine_tcr_dataset_triage,
)


def test_build_followup_dataset_triage_ranks_ready_specific_sets_first() -> None:
    triage = build_followup_dataset_triage(
        pd.DataFrame(
            [
                {
                    "dataset_id": "generic",
                    "short_name": "Generic CRC",
                    "sample_count": 215,
                    "donor_count": 215,
                    "paired_alpha_beta": False,
                    "hla_available": False,
                    "antigen_specific": False,
                    "tumor_tissue": False,
                    "ls_status_available": False,
                    "access_status": "public_check",
                    "priority_grade": "C",
                },
                {
                    "dataset_id": "specific",
                    "short_name": "LS neoAg scTCR",
                    "sample_count": 36_554,
                    "donor_count": 6,
                    "paired_alpha_beta": True,
                    "hla_available": True,
                    "antigen_specific": True,
                    "tumor_tissue": False,
                    "ls_status_available": True,
                    "access_status": "public_check",
                    "priority_grade": "A",
                },
                {
                    "dataset_id": "controlled",
                    "short_name": "Controlled dMMR ICI",
                    "sample_count": 0,
                    "donor_count": 0,
                    "paired_alpha_beta": False,
                    "hla_available": True,
                    "antigen_specific": False,
                    "tumor_tissue": True,
                    "ls_status_available": False,
                    "access_status": "controlled",
                    "priority_grade": "blocked",
                },
            ]
        )
    )

    assert list(triage.columns) == list(FOLLOWUP_DATASET_TRIAGE_COLUMNS)
    assert triage["dataset_id"].tolist() == ["specific", "generic", "controlled"]
    assert triage["priority_rank"].tolist() == [1, 2, 3]
    assert triage.loc[0, "priority_score"] > triage.loc[1, "priority_score"]
    assert triage.loc[2, "priority_score"] < 0


def test_build_followup_dataset_triage_handles_empty_inputs() -> None:
    triage = build_followup_dataset_triage(pd.DataFrame())

    assert list(triage.columns) == list(FOLLOWUP_DATASET_TRIAGE_COLUMNS)
    assert triage.empty


def test_build_followup_dataset_triage_keeps_unreleased_tissue_sets_but_deprioritizes_them() -> None:
    triage = build_followup_dataset_triage(
        pd.DataFrame(
            [
                {
                    "dataset_id": "public_tumor",
                    "short_name": "Public tumor",
                    "sample_count": 9,
                    "donor_count": 9,
                    "paired_alpha_beta": False,
                    "hla_available": False,
                    "antigen_specific": False,
                    "tumor_tissue": True,
                    "ls_status_available": False,
                    "access_status": "public_check",
                    "priority_grade": "A",
                },
                {
                    "dataset_id": "unreleased_lesion",
                    "short_name": "Unreleased lesion",
                    "sample_count": 14,
                    "donor_count": 14,
                    "paired_alpha_beta": False,
                    "hla_available": True,
                    "antigen_specific": False,
                    "tumor_tissue": True,
                    "ls_status_available": True,
                    "access_status": "unreleased",
                    "priority_grade": "A",
                },
            ]
        )
    )

    assert triage["dataset_id"].tolist() == ["public_tumor", "unreleased_lesion"]
    assert triage.loc[0, "priority_score"] == 6
    assert triage.loc[1, "priority_score"] == 5


def test_build_vaccine_tcr_dataset_triage_prioritizes_pre_post_clone_maps() -> None:
    triage = build_vaccine_tcr_dataset_triage(
        pd.DataFrame(
            [
                {
                    "study_id": "historical",
                    "short_name": "Historical",
                    "year": 2017,
                    "patient_count": 6,
                    "has_pre_vaccine_tcr": True,
                    "has_post_vaccine_tcr": True,
                    "has_paired_alpha_beta": False,
                    "has_peptide_clone_map": False,
                    "hla_available": True,
                    "clone_timecourse": False,
                    "clinical_endpoint": "recurrence",
                    "access_status": "on_request",
                    "priority_grade": "C",
                },
                {
                    "study_id": "mapped",
                    "short_name": "Mapped",
                    "year": 2025,
                    "patient_count": 8,
                    "has_pre_vaccine_tcr": True,
                    "has_post_vaccine_tcr": True,
                    "has_paired_alpha_beta": True,
                    "has_peptide_clone_map": True,
                    "hla_available": True,
                    "clone_timecourse": True,
                    "clinical_endpoint": "RFS",
                    "access_status": "public_check",
                    "priority_grade": "A",
                },
                {
                    "study_id": "blocked",
                    "short_name": "Blocked",
                    "year": 2024,
                    "patient_count": 1,
                    "has_pre_vaccine_tcr": False,
                    "has_post_vaccine_tcr": True,
                    "has_paired_alpha_beta": False,
                    "has_peptide_clone_map": True,
                    "hla_available": True,
                    "clone_timecourse": False,
                    "clinical_endpoint": "",
                    "access_status": "controlled",
                    "priority_grade": "blocked",
                },
            ]
        )
    )

    assert list(triage.columns) == list(VACCINE_TCR_DATASET_TRIAGE_COLUMNS)
    assert triage["study_id"].tolist() == ["mapped", "historical", "blocked"]
    assert triage["priority_rank"].tolist() == [1, 2, 3]
    assert triage.loc[0, "priority_score"] > triage.loc[1, "priority_score"]
    assert triage.loc[2, "priority_score"] < 0


def test_build_response_dataset_triage_prioritizes_prepost_antigen_outcomes() -> None:
    triage = build_response_dataset_triage(
        icb_datasets=pd.DataFrame(
            [
                {
                    "study_id": "tumor_sc",
                    "short_name": "Tumor scTCR",
                    "cancer_type": "NSCLC",
                    "therapy": "anti-PD-1",
                    "patient_count": 9,
                    "cd8_cell_count": 100_000,
                    "paired_alpha_beta": True,
                    "has_tumor_response": True,
                    "has_mana_specificity": True,
                    "has_viral_specificity": True,
                    "access_status": "public",
                    "priority_grade": "A",
                }
            ]
        ),
        vaccine_datasets=pd.DataFrame(
            [
                {
                    "study_id": "on_request_vaccine",
                    "short_name": "On-request vaccine",
                    "cancer_type": "melanoma",
                    "vaccine_platform": "peptide vaccine",
                    "patient_count": 6,
                    "tcr_assay": "pre/post scTCR",
                    "has_pre_vaccine_tcr": True,
                    "has_post_vaccine_tcr": True,
                    "has_paired_alpha_beta": False,
                    "has_peptide_clone_map": True,
                    "hla_available": True,
                    "clone_timecourse": False,
                    "clinical_endpoint": "recurrence",
                    "access_status": "on_request",
                    "priority_grade": "C",
                },
                {
                    "study_id": "mapped_vaccine",
                    "short_name": "Mapped vaccine",
                    "cancer_type": "PDAC",
                    "vaccine_platform": "RNA neoantigen vaccine",
                    "patient_count": 8,
                    "tcr_assay": "longitudinal bulk TCR-beta plus scTCR",
                    "has_pre_vaccine_tcr": True,
                    "has_post_vaccine_tcr": True,
                    "has_paired_alpha_beta": True,
                    "has_peptide_clone_map": True,
                    "hla_available": True,
                    "clone_timecourse": True,
                    "clinical_endpoint": "vaccine responder status",
                    "access_status": "public_check",
                    "priority_grade": "A",
                }
            ]
        ),
        followup_datasets=pd.DataFrame(
            [
                {
                    "dataset_id": "ls_background",
                    "short_name": "LS background",
                    "disease_context": "Lynch syndrome",
                    "assay": "bulk TCRseq",
                    "sample_context": "blood",
                    "sample_count": 277,
                    "donor_count": 277,
                    "paired_alpha_beta": False,
                    "hla_available": True,
                    "antigen_specific": False,
                    "access_status": "done",
                    "priority_grade": "B",
                }
            ]
        ),
    )

    assert list(triage.columns) == list(RESPONSE_DATASET_TRIAGE_COLUMNS)
    assert triage["dataset_id"].tolist() == [
        "mapped_vaccine",
        "on_request_vaccine",
        "tumor_sc",
        "ls_background",
    ]
    assert triage["priority_rank"].tolist() == [1, 2, 3, 4]
    assert triage.loc[0, "verdict"] == "best_prepost_antigen_test"
    assert (
        triage.loc[triage["dataset_id"].eq("tumor_sc"), "verdict"].item()
        == "antigen_labelled_response_context"
    )
    assert triage.loc[triage["dataset_id"].eq("ls_background"), "has_deep_denominator"].item()
    assert (
        triage.loc[
            triage["dataset_id"].eq("on_request_vaccine"),
            "verdict",
        ].item()
        == "controlled_prepost_antigen_test"
    )


def test_build_response_dataset_triage_handles_empty_inputs() -> None:
    triage = build_response_dataset_triage(
        pd.DataFrame(),
        pd.DataFrame(),
        pd.DataFrame(),
    )

    assert list(triage.columns) == list(RESPONSE_DATASET_TRIAGE_COLUMNS)
    assert triage.empty
