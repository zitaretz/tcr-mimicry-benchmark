import pandas as pd
import pytest

from tcrmimicry.features import (
    BENCHMARK_FEATURE_COLUMNS,
    build_benchmark_features,
)


def test_build_benchmark_features_scores_cdr3s_and_peptides() -> None:
    features = build_benchmark_features(
        pd.DataFrame(
            [
                _row(
                    example_id="positive-1",
                    label=1,
                    hla_match=True,
                    trav_match=True,
                    ls_cdr3a="CAVAAA",
                    viral_cdr3a="CAVABB",
                    ls_cdr3b="CASSLGQ",
                    viral_cdr3b="CASSLGQ",
                    ls_peptide="TQLARFFPI",
                    viral_peptide="TQLVRFFPI",
                    peptide_same_length=True,
                    peptide_length_delta=0,
                    peptide_identity=8 / 9,
                    peptide_edit_distance=1,
                    peptide_edit_similarity=8 / 9,
                )
            ]
        )
    )

    row = features.iloc[0]

    assert list(features.columns) == list(BENCHMARK_FEATURE_COLUMNS)
    assert row["hla_match"] == 1
    assert row["trav_match"] == 1
    assert row["traj_match"] == 0
    assert row["cdr3a_pair_available"] == 1
    assert row["ls_cdr3a_length"] == 6
    assert row["viral_cdr3a_length"] == 6
    assert row["cdr3a_length_delta"] == 0
    assert row["cdr3a_edit_distance"] == 2
    assert row["cdr3a_edit_similarity"] == pytest.approx(4 / 6)
    assert row["cdr3b_edit_distance"] == 0
    assert row["cdr3b_edit_similarity"] == 1
    assert row["peptide_identity_available"] == 1
    assert row["peptide_identity"] == pytest.approx(8 / 9)
    assert row["peptide_edit_similarity"] == pytest.approx(8 / 9)


def test_build_benchmark_features_scores_missing_alpha_pairs() -> None:
    features = build_benchmark_features(
        pd.DataFrame(
            [
                _row(
                    ls_cdr3a="CAVAAA",
                    viral_cdr3a=None,
                    ls_cdr3b="CASSLGQ",
                    viral_cdr3b="CASSLAGQ",
                    ls_peptide="TQLARFFPI",
                    viral_peptide="GLCTLVAML",
                    peptide_same_length="true",
                    peptide_length_delta=0,
                    peptide_identity=0,
                    peptide_edit_distance=9,
                    peptide_edit_similarity=0,
                )
            ]
        )
    )

    row = features.iloc[0]

    assert row["cdr3a_pair_available"] == 0
    assert row["viral_cdr3a_length"] == 0
    assert row["cdr3a_length_delta"] == -6
    assert row["cdr3a_edit_distance"] == 6
    assert row["cdr3a_edit_similarity"] == 0
    assert row["cdr3b_edit_distance"] == 1
    assert row["cdr3b_edit_similarity"] == pytest.approx(7 / 8)
    assert row["peptide_same_length"] == 1


def test_build_benchmark_features_fills_missing_peptide_identity() -> None:
    features = build_benchmark_features(
        pd.DataFrame(
            [
                _row(
                    ls_peptide="TQLARFFPI",
                    viral_peptide="TQLARFFPIV",
                    peptide_same_length=False,
                    peptide_length_delta=1,
                    peptide_identity=None,
                    peptide_edit_distance=1,
                    peptide_edit_similarity=0.9,
                )
            ]
        )
    )

    row = features.iloc[0]

    assert row["peptide_same_length"] == 0
    assert row["peptide_length_delta"] == 1
    assert row["peptide_identity_available"] == 0
    assert row["peptide_identity"] == 0
    assert features.loc[:, BENCHMARK_FEATURE_COLUMNS].isna().sum().sum() == 0


def test_build_benchmark_features_returns_empty_schema_without_rows() -> None:
    features = build_benchmark_features(pd.DataFrame())

    assert features.empty
    assert list(features.columns) == list(BENCHMARK_FEATURE_COLUMNS)


def _row(**kwargs: object) -> dict[str, object]:
    row = {
        "example_id": "example-1",
        "label": 0,
        "example_type": "hla_matched_cdr3b_mismatched",
        "hla_match": False,
        "trav_match": False,
        "traj_match": False,
        "trbv_match": False,
        "trbj_match": False,
        "ls_clone_id": "clone-a",
        "ls_epitope": "RNF43-3",
        "ls_peptide": "TQLARFFPI",
        "ls_epitope_source": "RNF43",
        "ls_hla": "HLA-A*02:01",
        "ls_cdr3a": "CAVAAA",
        "ls_cdr3b": "CASSLGQ",
        "viral_source_db": "VDJdb",
        "viral_source_record": "vdjdb:1",
        "viral_antigen_species": "YFV",
        "viral_hla": "HLA-A*02:01",
        "viral_cdr3a": "CAVBBB",
        "viral_cdr3b": "CASSLAGQ",
        "viral_peptide": "LLWNGPMAV",
        "peptide_same_length": True,
        "peptide_length_delta": 0,
        "peptide_identity": 0.0,
        "peptide_edit_distance": 9,
        "peptide_edit_similarity": 0.0,
    }
    row.update(kwargs)
    return row
