import pandas as pd

from tcrmimicry.soton import (
    SOTON_LS_VIRAL_OVERLAP_COLUMNS,
    SOTON_LS_VIRAL_SUMMARY_COLUMNS,
    SOTON_SAMPLE_CONTEXT_COLUMNS,
    SOTON_SAMPLE_TYPE_CONTEXT_COLUMNS,
    SOTON_TCRB_COLUMNS,
    SOTON_TRB_SAMPLE_COLUMNS,
    build_soton_ls_viral_overlap,
    build_soton_ls_viral_summary,
    build_soton_sample_context,
    build_soton_sample_type_context,
    build_soton_trb_sample_manifest,
    normalize_soton_airr_rearrangements,
)


def test_build_soton_trb_sample_manifest_keeps_nested_trb_repertoires() -> None:
    manifest = build_soton_trb_sample_manifest(
        [
            _repertoire("rep-trb", "CRA-1_TCRB_tumour", "TRB", "tumour"),
            _repertoire("rep-igh", "CRA-1_IGH_tumour", "IGH", "tumour"),
            _repertoire("rep-other", "CRA-1_TCRB_normal", "TRB", "normal", study_id="other"),
        ]
    )

    assert list(manifest.columns) == list(SOTON_TRB_SAMPLE_COLUMNS)
    assert manifest.to_dict("records") == [
        {
            "sample_id": "CRA-1_TCRB_tumour",
            "patient_id": "CRA-1",
            "repertoire_id": "rep-trb",
            "sample_type": "tumor",
            "tissue": "ascending colon",
            "diagnosis": "adenocarcinoma",
            "disease_stage": "II",
        }
    ]


def test_normalize_soton_airr_rearrangements_keeps_productive_trb_rows() -> None:
    normalized = normalize_soton_airr_rearrangements(
        rearrangements=pd.DataFrame(
            {
                "repertoire_id": ["rep-trb", "rep-trb", "rep-trb"],
                "productive": [True, False, True],
                "locus": ["TRB", "TRB", "IGH"],
                "junction_aa": [" CASSA ", "CASFAIL", "CARFAIL"],
                "v_call": ["TRBV5-5*01,TRBV5-5*02", "TRBV6*01", "IGHV1*01"],
                "j_call": ["TRBJ1-6*01", "TRBJ1-2*01", "IGHJ1*01"],
                "duplicate_count": [2, 3, 4],
            }
        ),
        sample_manifest=_manifest(),
    )

    assert list(normalized.columns) == list(SOTON_TCRB_COLUMNS)
    assert normalized.to_dict("records") == [
        {
            "sample_id": "CRA-1_TCRB_tumour",
            "patient_id": "CRA-1",
            "repertoire_id": "rep-trb",
            "sample_type": "tumor",
            "tissue": "ascending colon",
            "diagnosis": "adenocarcinoma",
            "disease_stage": "II",
            "cdr3b": "CASSA",
            "trbv": "TRBV5-5",
            "trbj": "TRBJ1-6",
            "templates": 2,
            "seq_reads": 2,
            "productive_frequency": 1.0,
        }
    ]


def test_soton_overlap_and_summary_match_exact_beta_keys() -> None:
    overlap = build_soton_ls_viral_overlap(
        tcrb=_tcrb(),
        beta_groups=_beta_groups(),
    )
    summary = build_soton_ls_viral_summary(_beta_groups(), overlap)

    assert list(overlap.columns) == list(SOTON_LS_VIRAL_OVERLAP_COLUMNS)
    assert overlap["sample_id"].tolist() == ["CRA-1_TCRB_tumour"]
    assert overlap["templates"].tolist() == [2]

    assert list(summary.columns) == list(SOTON_LS_VIRAL_SUMMARY_COLUMNS)
    assert summary["beta_group_id"].tolist() == ["group-a", "group-b"]

    hit = summary.loc[summary["beta_group_id"].eq("group-a")].iloc[0]
    assert hit["soton_beta_row_count"] == 1
    assert hit["soton_sample_count"] == 1
    assert hit["soton_patient_count"] == 1
    assert hit["soton_tumor_sample_count"] == 1
    assert hit["soton_normal_sample_count"] == 0
    assert hit["soton_templates"] == 2
    assert hit["soton_sample_ids"] == "CRA-1_TCRB_tumour"

    miss = summary.loc[summary["beta_group_id"].eq("group-b")].iloc[0]
    assert miss["soton_beta_row_count"] == 0
    assert miss["soton_sample_ids"] == ""


def test_soton_sample_context_keeps_zero_hit_denominators() -> None:
    overlap = build_soton_ls_viral_overlap(
        tcrb=_tcrb(),
        beta_groups=_beta_groups(),
    )

    sample_context = build_soton_sample_context(
        tcrb=_tcrb(),
        overlap=overlap,
    )
    sample_type_context = build_soton_sample_type_context(sample_context)

    assert list(sample_context.columns) == list(SOTON_SAMPLE_CONTEXT_COLUMNS)
    assert sample_context["sample_id"].tolist() == [
        "CRA-1_TCRB_normal",
        "CRA-1_TCRB_tumour",
    ]

    normal = sample_context.loc[sample_context["sample_type"].eq("normal")].iloc[0]
    assert normal["productive_beta_count"] == 1
    assert normal["exact_ls_viral_overlap_count"] == 0
    assert normal["exact_ls_viral_epitope_ids"] == ""

    tumor = sample_context.loc[sample_context["sample_type"].eq("tumor")].iloc[0]
    assert tumor["productive_beta_count"] == 1
    assert tumor["exact_ls_viral_overlap_count"] == 1
    assert tumor["exact_ls_viral_beta_group_count"] == 1
    assert tumor["exact_ls_viral_template_count"] == 2
    assert tumor["exact_ls_viral_epitope_ids"] == "RNF43-3"
    assert tumor["exact_ls_viral_species"] == "YFV"

    assert list(sample_type_context.columns) == list(SOTON_SAMPLE_TYPE_CONTEXT_COLUMNS)
    assert sample_type_context["sample_type"].tolist() == ["normal", "tumor"]
    assert sample_type_context["sample_count"].tolist() == [1, 1]
    assert sample_type_context["exact_ls_viral_hit_sample_count"].tolist() == [0, 1]
    assert sample_type_context["exact_ls_viral_hit_sample_fraction"].tolist() == [0.0, 1.0]


def _repertoire(
    repertoire_id: str,
    sample_id: str,
    locus: str,
    sample_type: str,
    study_id: str = "SOTON_iSci_11311R1",
) -> dict[str, object]:
    return {
        "repertoire_id": repertoire_id,
        "study": {"study_id": study_id},
        "subject": {
            "subject_id": "CRA-1",
            "diagnosis": [
                {
                    "disease_diagnosis": {"label": "adenocarcinoma"},
                    "disease_stage": "II",
                }
            ],
        },
        "sample": [
            {
                "sample_id": sample_id,
                "disease_state_sample": sample_type,
                "tissue": {"label": "ascending colon"},
                "pcr_target": [{"pcr_target_locus": locus}],
            }
        ],
    }


def _manifest() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["CRA-1_TCRB_tumour"],
            "patient_id": ["CRA-1"],
            "repertoire_id": ["rep-trb"],
            "sample_type": ["tumor"],
            "tissue": ["ascending colon"],
            "diagnosis": ["adenocarcinoma"],
            "disease_stage": ["II"],
        }
    )


def _tcrb() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["CRA-1_TCRB_tumour", "CRA-1_TCRB_normal"],
            "patient_id": ["CRA-1", "CRA-1"],
            "repertoire_id": ["rep-tumor", "rep-normal"],
            "sample_type": ["tumor", "normal"],
            "tissue": ["ascending colon", "ascending colon"],
            "diagnosis": ["adenocarcinoma", "adenocarcinoma"],
            "disease_stage": ["II", "II"],
            "cdr3b": ["CASSA", "CASSA"],
            "trbv": ["TRBV5-5", "TRBV6"],
            "trbj": ["TRBJ1-6", "TRBJ1-6"],
            "templates": [2, 3],
            "seq_reads": [2, 3],
            "productive_frequency": [0.2, 0.3],
        }
    )


def _beta_groups() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "beta_group_id": ["group-a", "group-b"],
            "epitope_id": ["RNF43-3", "MSH3"],
            "hla": ["HLA-A*02:01", "HLA-A*02:01"],
            "cdr3b": ["CASSA", "CASSB"],
            "trbv": ["TRBV5-5", "TRBV7-2"],
            "trbj": ["TRBJ1-6", "TRBJ2-7"],
            "has_viral_neighbor": [True, False],
            "has_exact_viral_cdr3b_reuse": [True, False],
            "best_viral_antigen_species": ["YFV", ""],
            "best_viral_epitope": ["LLWNGPMAV", ""],
        }
    )
