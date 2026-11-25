import pandas as pd
import pytest

from tcrmimicry.baselines import (
    BASELINE_METRIC_COLUMNS,
    BASELINE_SCORE_COLUMNS,
    build_baseline_scores,
    summarize_baseline_scores,
)


def test_build_baseline_scores_combines_simple_feature_scores() -> None:
    scores = build_baseline_scores(
        pd.DataFrame(
            [
                _row(
                    hla_match=1,
                    trav_match=1,
                    traj_match=0,
                    trbv_match=1,
                    trbj_match=0,
                    cdr3a_edit_similarity=0.25,
                    cdr3b_edit_similarity=1.0,
                    peptide_identity=0.5,
                    peptide_edit_similarity=0.75,
                )
            ]
        )
    )

    row = scores.iloc[0]

    assert list(scores.columns) == list(BASELINE_SCORE_COLUMNS)
    assert row["score_hla_match"] == 1
    assert row["score_tcr_gene_match_fraction"] == 0.5
    assert row["score_cdr3_mean_similarity"] == 0.625
    assert row["score_peptide_identity"] == 0.5
    assert row["score_peptide_edit_similarity"] == 0.75
    assert row["score_hla_gene_peptide_mean"] == pytest.approx(0.75)


def test_summarize_baseline_scores_scores_positive_rankings() -> None:
    scores = build_baseline_scores(
        pd.DataFrame(
            [
                _row(example_id="a", label=1, peptide_edit_similarity=0.9),
                _row(example_id="b", label=0, peptide_edit_similarity=0.2),
                _row(example_id="c", label=0, peptide_edit_similarity=0.4),
            ]
        )
    )

    metrics = summarize_baseline_scores(scores)

    assert list(metrics.columns) == list(BASELINE_METRIC_COLUMNS)

    peptide = metrics.set_index("score_name").loc["score_peptide_edit_similarity"]
    assert peptide["rows"] == 3
    assert peptide["positives"] == 1
    assert peptide["negatives"] == 2
    assert peptide["average_precision"] == 1
    assert peptide["roc_auc"] == 1
    assert peptide["precision_at_positives"] == 1
    assert peptide["positive_median"] == 0.9
    assert peptide["negative_median"] == pytest.approx(0.3)


def test_summarize_baseline_scores_handles_single_class_labels() -> None:
    scores = build_baseline_scores(pd.DataFrame([_row(label=0)]))
    metrics = summarize_baseline_scores(scores)

    assert metrics["positives"].eq(0).all()
    assert metrics["negatives"].eq(1).all()
    assert metrics["average_precision"].isna().all()
    assert metrics["roc_auc"].isna().all()
    assert metrics["precision_at_positives"].isna().all()


def test_baseline_builders_return_empty_schemas_without_rows() -> None:
    scores = build_baseline_scores(pd.DataFrame())
    metrics = summarize_baseline_scores(scores)

    assert scores.empty
    assert list(scores.columns) == list(BASELINE_SCORE_COLUMNS)
    assert metrics.empty
    assert list(metrics.columns) == list(BASELINE_METRIC_COLUMNS)


def _row(**kwargs: object) -> dict[str, object]:
    row = {
        "example_id": "example-1",
        "label": 0,
        "example_type": "hla_matched_cdr3b_mismatched",
        "ls_clone_id": "clone-a",
        "ls_epitope": "RNF43-3",
        "ls_hla": "HLA-A*02:01",
        "viral_source_record": "vdjdb:1",
        "viral_antigen_species": "YFV",
        "viral_hla": "HLA-A*02:01",
        "hla_match": 1,
        "trav_match": 0,
        "traj_match": 0,
        "trbv_match": 0,
        "trbj_match": 0,
        "cdr3a_edit_similarity": 0.0,
        "cdr3b_edit_similarity": 0.0,
        "peptide_identity": 0.0,
        "peptide_edit_similarity": 0.0,
    }
    row.update(kwargs)
    return row
