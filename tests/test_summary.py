import pandas as pd
import pytest

from tcrmimicry.summary import (
    CLONE_SUMMARY_COLUMNS,
    HLA_SUMMARY_COLUMNS,
    PEPTIDE_QUANTILE_COLUMNS,
    VIRAL_SPECIES_SUMMARY_COLUMNS,
    build_benchmark_summary,
    summarize_by_clone,
    summarize_by_hla,
    summarize_by_viral_species,
    summarize_peptide_quantiles,
)


def test_build_benchmark_summary_returns_all_tables() -> None:
    summaries = build_benchmark_summary(_benchmark())

    assert set(summaries) == {
        "clone_summary",
        "hla_summary",
        "viral_species_summary",
        "peptide_quantiles",
    }


def test_summarize_by_clone_counts_positives_and_controls() -> None:
    summary = summarize_by_clone(_benchmark())

    assert list(summary.columns) == list(CLONE_SUMMARY_COLUMNS)
    assert summary.set_index("ls_clone_id")["positive_count"].to_dict() == {
        "clone-a": 1,
        "clone-b": 0,
    }
    assert summary.set_index("ls_clone_id")["control_count"].to_dict() == {
        "clone-a": 1,
        "clone-b": 1,
    }


def test_summarize_by_hla_counts_label_hla_pairs() -> None:
    summary = summarize_by_hla(_benchmark())

    assert list(summary.columns) == list(HLA_SUMMARY_COLUMNS)
    assert summary["rows"].sum() == 3
    assert set(summary["ls_hla"]) == {"HLA-A*02:01", "HLA-B*07:02"}
    assert set(summary["viral_hla"]) == {"HLA-A*02:01", "HLA-B*07:02"}


def test_summarize_by_viral_species_counts_species() -> None:
    summary = summarize_by_viral_species(_benchmark())

    assert list(summary.columns) == list(VIRAL_SPECIES_SUMMARY_COLUMNS)
    assert summary.set_index(["label", "viral_antigen_species"])["rows"].to_dict() == {
        (1, "CMV"): 1,
        (0, "EBV"): 1,
        (0, "InfluenzaA"): 1,
    }


def test_summarize_peptide_quantiles_scores_by_label() -> None:
    summary = summarize_peptide_quantiles(_benchmark())

    assert list(summary.columns) == list(PEPTIDE_QUANTILE_COLUMNS)
    by_label = summary.set_index("label")
    assert by_label.loc[1, "rows"] == 1
    assert by_label.loc[1, "peptide_edit_similarity_median"] == 0.9
    assert by_label.loc[0, "rows"] == 2
    assert by_label.loc[0, "peptide_edit_similarity_median"] == pytest.approx(0.3)


def _benchmark() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _row(
                example_id="positive-1",
                label=1,
                example_type="exact_cdr3b_reuse",
                ls_clone_id="clone-a",
                ls_epitope="RNF43-3",
                ls_hla="HLA-A*02:01",
                viral_antigen_species="CMV",
                viral_hla="HLA-A*02:01",
                viral_source_record="vdjdb:1",
                viral_peptide="TQLARFFPI",
                hla_match=True,
                peptide_same_length=True,
                peptide_edit_similarity=0.9,
                peptide_identity=0.9,
            ),
            _row(
                example_id="negative-1",
                label=0,
                example_type="hla_matched_cdr3b_mismatched",
                ls_clone_id="clone-a",
                ls_epitope="RNF43-3",
                ls_hla="HLA-A*02:01",
                viral_antigen_species="EBV",
                viral_hla="HLA-A*02:01",
                viral_source_record="vdjdb:2",
                viral_peptide="GLCTLVAML",
                hla_match=True,
                peptide_same_length=True,
                peptide_edit_similarity=0.2,
                peptide_identity=0.2,
            ),
            _row(
                example_id="negative-2",
                label=0,
                example_type="hla_matched_cdr3b_mismatched",
                ls_clone_id="clone-b",
                ls_epitope="BMPR2",
                ls_hla="HLA-B*07:02",
                viral_antigen_species="InfluenzaA",
                viral_hla="HLA-B*07:02",
                viral_source_record="vdjdb:3",
                viral_peptide="GILGFVFTL",
                hla_match=True,
                peptide_same_length=False,
                peptide_edit_similarity=0.4,
                peptide_identity=None,
            ),
        ]
    )


def _row(**kwargs: object) -> dict[str, object]:
    row = {
        "example_id": "",
        "label": 0,
        "example_type": "",
        "sequence_match_level": "cdr3b",
        "sample_rank": "",
        "random_seed": "",
        "hla_match": False,
        "cdr3b_match": False,
        "cdr3a_match": False,
        "trav_match": False,
        "traj_match": False,
        "trbv_match": False,
        "trbj_match": False,
        "ls_clone_id": "",
        "ls_epitope": "",
        "ls_peptide": "",
        "ls_epitope_source": "",
        "ls_hla": "",
        "ls_cdr3a": "",
        "ls_trav": "",
        "ls_traj": "",
        "ls_cdr3b": "",
        "ls_trbv": "",
        "ls_trbj": "",
        "viral_source_db": "VDJdb",
        "viral_source_record": "",
        "viral_complex_id": "",
        "viral_epitope": "",
        "viral_peptide": "",
        "viral_epitope_source": "",
        "viral_antigen_species": "",
        "viral_hla": "",
        "viral_mhc_a": "",
        "viral_mhc_b": "B2M",
        "viral_cdr3a": "",
        "viral_trav": "",
        "viral_traj": "",
        "viral_cdr3b": "",
        "viral_trbv": "",
        "viral_trbj": "",
        "viral_vdjdb_score": 1,
        "viral_reference": "PMID:1",
        "peptide_same_length": False,
        "peptide_length_delta": 0,
        "peptide_identity": None,
        "peptide_edit_distance": 1,
        "peptide_edit_similarity": 0.0,
    }
    row.update(kwargs)
    return row
