"""Simple baseline scores for labeled LS-vs-viral examples."""

from __future__ import annotations

import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

BASELINE_SCORE_ID_COLUMNS = (
    "example_id",
    "label",
    "example_type",
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "viral_source_record",
    "viral_antigen_species",
    "viral_hla",
)

BASELINE_SCORE_VALUE_COLUMNS = (
    "score_hla_match",
    "score_tcr_gene_match_fraction",
    "score_cdr3a_edit_similarity",
    "score_cdr3b_edit_similarity",
    "score_cdr3_mean_similarity",
    "score_peptide_identity",
    "score_peptide_edit_similarity",
    "score_hla_gene_peptide_mean",
)

LABEL_DEFINITIONAL_SCORE_COLUMNS = frozenset(
    {
        "score_tcr_gene_match_fraction",
        "score_cdr3a_edit_similarity",
        "score_cdr3b_edit_similarity",
        "score_cdr3_mean_similarity",
        "score_hla_gene_peptide_mean",
    }
)

BENCHMARK_LEADERBOARD_SCORE_COLUMNS = (
    "score_peptide_identity",
    "score_peptide_edit_similarity",
)

BASELINE_SCORE_COLUMNS = (
    *BASELINE_SCORE_ID_COLUMNS,
    *BASELINE_SCORE_VALUE_COLUMNS,
)

BASELINE_METRIC_COLUMNS = (
    "score_name",
    "rows",
    "positives",
    "negatives",
    "average_precision",
    "roc_auc",
    "precision_at_positives",
    "positive_median",
    "negative_median",
    "positive_max",
    "negative_max",
)

TCR_GENE_MATCH_COLUMNS = (
    "trav_match",
    "traj_match",
    "trbv_match",
    "trbj_match",
)


def build_baseline_scores(features: pd.DataFrame) -> pd.DataFrame:
    """Build untrained diagnostic scores from benchmark features."""
    if features.empty:
        return pd.DataFrame(columns=BASELINE_SCORE_COLUMNS)

    rows = [_score_row(row) for row in features.to_dict("records")]
    return pd.DataFrame(rows, columns=BASELINE_SCORE_COLUMNS)


def summarize_baseline_scores(scores: pd.DataFrame) -> pd.DataFrame:
    """Summarize how each diagnostic score ranks positive examples."""
    if scores.empty:
        return pd.DataFrame(columns=BASELINE_METRIC_COLUMNS)

    rows = []
    for score_name in BASELINE_SCORE_VALUE_COLUMNS:
        score_values = pd.to_numeric(scores[score_name], errors="coerce").fillna(0.0)
        labels = pd.to_numeric(scores["label"], errors="raise").astype(int)
        positives = labels.eq(1)
        negatives = labels.eq(0)

        rows.append(
            {
                "score_name": score_name,
                "rows": len(scores),
                "positives": int(positives.sum()),
                "negatives": int(negatives.sum()),
                "average_precision": _average_precision(labels, score_values),
                "roc_auc": _roc_auc(labels, score_values),
                "precision_at_positives": _precision_at_positives(
                    scores,
                    labels=labels,
                    score_values=score_values,
                ),
                "positive_median": _median(score_values, positives),
                "negative_median": _median(score_values, negatives),
                "positive_max": _max(score_values, positives),
                "negative_max": _max(score_values, negatives),
            }
        )

    return pd.DataFrame(rows, columns=BASELINE_METRIC_COLUMNS)


def _score_row(row: dict[str, object]) -> dict[str, object]:
    tcr_gene_score = _mean(row, TCR_GENE_MATCH_COLUMNS)
    cdr3a_score = _float(row["cdr3a_edit_similarity"])
    cdr3b_score = _float(row["cdr3b_edit_similarity"])
    peptide_score = _float(row["peptide_edit_similarity"])

    return {
        "example_id": str(row["example_id"]),
        "label": int(row["label"]),
        "example_type": str(row["example_type"]),
        "ls_clone_id": str(row["ls_clone_id"]),
        "ls_epitope": str(row["ls_epitope"]),
        "ls_hla": str(row["ls_hla"]),
        "viral_source_record": str(row["viral_source_record"]),
        "viral_antigen_species": str(row["viral_antigen_species"]),
        "viral_hla": str(row["viral_hla"]),
        "score_hla_match": _float(row["hla_match"]),
        "score_tcr_gene_match_fraction": tcr_gene_score,
        "score_cdr3a_edit_similarity": cdr3a_score,
        "score_cdr3b_edit_similarity": cdr3b_score,
        "score_cdr3_mean_similarity": (cdr3a_score + cdr3b_score) / 2,
        "score_peptide_identity": _float(row["peptide_identity"]),
        "score_peptide_edit_similarity": peptide_score,
        "score_hla_gene_peptide_mean": (
            _float(row["hla_match"]) + tcr_gene_score + peptide_score
        )
        / 3,
    }


def _average_precision(labels: pd.Series, score_values: pd.Series) -> float | None:
    if labels.nunique() < 2:
        return None

    return float(average_precision_score(labels, score_values))


def _roc_auc(labels: pd.Series, score_values: pd.Series) -> float | None:
    if labels.nunique() < 2:
        return None

    return float(roc_auc_score(labels, score_values))


def _precision_at_positives(
    scores: pd.DataFrame,
    labels: pd.Series,
    score_values: pd.Series,
) -> float | None:
    positive_count = int(labels.sum())
    if positive_count == 0:
        return None

    ranked = (
        scores.loc[:, ["example_id", "label"]]
        .assign(_score=score_values)
        .sort_values(["_score", "example_id"], ascending=[False, True])
    )
    return float(ranked.head(positive_count)["label"].mean())


def _median(values: pd.Series, mask: pd.Series) -> float | None:
    if not mask.any():
        return None

    return float(values.loc[mask].median())


def _max(values: pd.Series, mask: pd.Series) -> float | None:
    if not mask.any():
        return None

    return float(values.loc[mask].max())


def _mean(row: dict[str, object], columns: tuple[str, ...]) -> float:
    return sum(_float(row[column]) for column in columns) / len(columns)


def _float(value: object) -> float:
    if pd.isna(value):
        return 0.0

    return float(value)
