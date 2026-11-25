import pandas as pd
import pytest

from tcrmimicry.report import (
    REPORT_BASELINE_LEADERBOARD_COLUMNS,
    REPORT_OVERVIEW_COLUMNS,
    REPORT_POSITIVE_CLONE_COLUMNS,
    REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS,
    build_baseline_leaderboard,
    build_benchmark_report,
    summarize_overview,
    summarize_positive_clones,
    summarize_positive_viral_species,
)


def test_build_benchmark_report_returns_all_tables() -> None:
    report = build_benchmark_report(
        clone_summary=_clone_summary(),
        viral_species_summary=_viral_species_summary(),
        peptide_quantiles=_peptide_quantiles(),
        baseline_metrics=_baseline_metrics(),
    )

    assert set(report) == {
        "overview",
        "positive_clones",
        "positive_viral_species",
        "baseline_leaderboard",
    }


def test_summarize_overview_builds_one_row_snapshot() -> None:
    overview = summarize_overview(
        clone_summary=_clone_summary(),
        viral_species_summary=_viral_species_summary(),
        peptide_quantiles=_peptide_quantiles(),
        baseline_metrics=_baseline_metrics(),
    )

    row = overview.iloc[0]

    assert list(overview.columns) == list(REPORT_OVERVIEW_COLUMNS)
    assert row["ls_clones"] == 3
    assert row["positive_ls_clones"] == 2
    assert row["positive_examples"] == 3
    assert row["control_examples"] == 300
    assert row["positive_hla_match_count"] == 2
    assert row["control_hla_match_count"] == 300
    assert row["positive_viral_species"] == 2
    assert row["positive_peptide_edit_similarity_median"] == pytest.approx(0.1)
    assert row["control_peptide_edit_similarity_median"] == pytest.approx(0.3)
    assert row["best_baseline_score"] == "score_cdr3b_edit_similarity"
    assert row["best_average_precision"] == 1.0


def test_summarize_positive_clones_filters_and_sorts_hits() -> None:
    positive_clones = summarize_positive_clones(_clone_summary())

    assert list(positive_clones.columns) == list(REPORT_POSITIVE_CLONE_COLUMNS)
    assert positive_clones["ls_clone_id"].tolist() == ["clone-c", "clone-a"]
    assert positive_clones["positive_count"].tolist() == [2, 1]


def test_summarize_positive_viral_species_filters_and_sorts_hits() -> None:
    positive_species = summarize_positive_viral_species(_viral_species_summary())

    assert list(positive_species.columns) == list(
        REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS
    )
    assert positive_species["viral_antigen_species"].tolist() == ["HBV", "YFV"]
    assert positive_species["positive_count"].tolist() == [2, 1]


def test_build_baseline_leaderboard_ranks_average_precision() -> None:
    leaderboard = build_baseline_leaderboard(_baseline_metrics())

    assert list(leaderboard.columns) == list(REPORT_BASELINE_LEADERBOARD_COLUMNS)
    assert leaderboard["rank"].tolist() == [1, 2]
    assert leaderboard["score_name"].tolist() == [
        "score_cdr3b_edit_similarity",
        "score_peptide_edit_similarity",
    ]


def test_build_benchmark_report_returns_empty_schemas_without_rows() -> None:
    report = build_benchmark_report(
        clone_summary=pd.DataFrame(),
        viral_species_summary=pd.DataFrame(),
        peptide_quantiles=pd.DataFrame(),
        baseline_metrics=pd.DataFrame(),
    )

    assert report["overview"].empty
    assert list(report["overview"].columns) == list(REPORT_OVERVIEW_COLUMNS)
    assert report["positive_clones"].empty
    assert list(report["positive_clones"].columns) == list(
        REPORT_POSITIVE_CLONE_COLUMNS
    )
    assert report["positive_viral_species"].empty
    assert list(report["positive_viral_species"].columns) == list(
        REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS
    )
    assert report["baseline_leaderboard"].empty
    assert list(report["baseline_leaderboard"].columns) == list(
        REPORT_BASELINE_LEADERBOARD_COLUMNS
    )


def _clone_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _clone("clone-a", "RNF43-3", positive_count=1),
            _clone("clone-b", "BMPR2", positive_count=0),
            _clone("clone-c", "TGFBR2-4", positive_count=2),
        ]
    )


def _clone(
    clone_id: str,
    epitope: str,
    positive_count: int,
) -> dict[str, object]:
    return {
        "ls_clone_id": clone_id,
        "ls_epitope": epitope,
        "ls_hla": "HLA-A*02:01",
        "positive_count": positive_count,
        "control_count": 100,
        "total_count": positive_count + 100,
        "positive_hla_match_count": min(positive_count, 1),
        "control_hla_match_count": 100,
    }


def _viral_species_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _viral_species(1, "HBV", rows=2),
            _viral_species(1, "YFV", rows=1),
            _viral_species(0, "CMV", rows=15),
        ]
    )


def _viral_species(
    label: int,
    species: str,
    rows: int,
) -> dict[str, object]:
    return {
        "label": label,
        "example_type": "exact_cdr3b_reuse" if label else "control",
        "viral_antigen_species": species,
        "rows": rows,
        "unique_ls_clones": rows,
        "unique_viral_peptides": 1,
        "median_peptide_edit_similarity": 0.1,
    }


def _peptide_quantiles() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _peptide_quantile(1, median=0.1),
            _peptide_quantile(0, median=0.3),
        ]
    )


def _peptide_quantile(label: int, median: float) -> dict[str, object]:
    return {
        "label": label,
        "example_type": "exact_cdr3b_reuse" if label else "control",
        "rows": 1,
        "same_length_count": 1,
        "peptide_edit_similarity_min": median,
        "peptide_edit_similarity_q25": median,
        "peptide_edit_similarity_median": median,
        "peptide_edit_similarity_q75": median,
        "peptide_edit_similarity_max": median,
        "peptide_identity_median": 0,
    }


def _baseline_metrics() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _baseline_metric("score_peptide_edit_similarity", average_precision=0.4),
            _baseline_metric("score_cdr3b_edit_similarity", average_precision=1.0),
        ]
    )


def _baseline_metric(
    score_name: str,
    average_precision: float,
) -> dict[str, object]:
    return {
        "score_name": score_name,
        "rows": 3,
        "positives": 1,
        "negatives": 2,
        "average_precision": average_precision,
        "roc_auc": average_precision,
        "precision_at_positives": average_precision,
        "positive_median": 0.9,
        "negative_median": 0.3,
        "positive_max": 0.9,
        "negative_max": 0.4,
    }
