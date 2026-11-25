"""Small report tables for the v0.1 benchmark snapshot."""

from __future__ import annotations

import pandas as pd

REPORT_OVERVIEW_COLUMNS = (
    "ls_clones",
    "positive_ls_clones",
    "positive_examples",
    "control_examples",
    "positive_hla_match_count",
    "control_hla_match_count",
    "positive_viral_species",
    "positive_peptide_edit_similarity_median",
    "control_peptide_edit_similarity_median",
    "best_baseline_score",
    "best_average_precision",
    "best_roc_auc",
)

REPORT_POSITIVE_CLONE_COLUMNS = (
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "positive_count",
    "positive_hla_match_count",
    "control_count",
)

REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS = (
    "viral_antigen_species",
    "positive_count",
    "unique_ls_clones",
    "unique_viral_peptides",
    "median_peptide_edit_similarity",
)

REPORT_BASELINE_LEADERBOARD_COLUMNS = (
    "rank",
    "score_name",
    "average_precision",
    "roc_auc",
    "precision_at_positives",
    "positive_median",
    "negative_median",
)


def build_benchmark_report(
    clone_summary: pd.DataFrame,
    viral_species_summary: pd.DataFrame,
    peptide_quantiles: pd.DataFrame,
    baseline_metrics: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Build compact report tables from benchmark summary outputs."""
    return {
        "overview": summarize_overview(
            clone_summary,
            viral_species_summary,
            peptide_quantiles,
            baseline_metrics,
        ),
        "positive_clones": summarize_positive_clones(clone_summary),
        "positive_viral_species": summarize_positive_viral_species(
            viral_species_summary
        ),
        "baseline_leaderboard": build_baseline_leaderboard(baseline_metrics),
    }


def summarize_overview(
    clone_summary: pd.DataFrame,
    viral_species_summary: pd.DataFrame,
    peptide_quantiles: pd.DataFrame,
    baseline_metrics: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize the benchmark into one row for the v0.1 report."""
    if clone_summary.empty:
        return pd.DataFrame(columns=REPORT_OVERVIEW_COLUMNS)

    positive_species = _positive_rows(viral_species_summary)
    positive_peptides = _label_row(peptide_quantiles, label=1)
    control_peptides = _label_row(peptide_quantiles, label=0)
    best_baseline = build_baseline_leaderboard(baseline_metrics).head(1)

    best_score = best_baseline.iloc[0] if not best_baseline.empty else None

    return pd.DataFrame(
        [
            {
                "ls_clones": len(clone_summary),
                "positive_ls_clones": int(
                    clone_summary["positive_count"].astype(int).gt(0).sum()
                ),
                "positive_examples": int(clone_summary["positive_count"].sum()),
                "control_examples": int(clone_summary["control_count"].sum()),
                "positive_hla_match_count": int(
                    clone_summary["positive_hla_match_count"].sum()
                ),
                "control_hla_match_count": int(
                    clone_summary["control_hla_match_count"].sum()
                ),
                "positive_viral_species": len(positive_species),
                "positive_peptide_edit_similarity_median": _optional_float(
                    positive_peptides,
                    "peptide_edit_similarity_median",
                ),
                "control_peptide_edit_similarity_median": _optional_float(
                    control_peptides,
                    "peptide_edit_similarity_median",
                ),
                "best_baseline_score": (
                    best_score["score_name"] if best_score is not None else ""
                ),
                "best_average_precision": (
                    best_score["average_precision"] if best_score is not None else None
                ),
                "best_roc_auc": best_score["roc_auc"] if best_score is not None else None,
            }
        ],
        columns=REPORT_OVERVIEW_COLUMNS,
    )


def summarize_positive_clones(clone_summary: pd.DataFrame) -> pd.DataFrame:
    """Keep LS clones that contributed exact-reuse positives."""
    if clone_summary.empty:
        return pd.DataFrame(columns=REPORT_POSITIVE_CLONE_COLUMNS)

    return (
        clone_summary.loc[clone_summary["positive_count"].astype(int).gt(0)]
        .loc[:, REPORT_POSITIVE_CLONE_COLUMNS]
        .sort_values(["positive_count", "ls_clone_id"], ascending=[False, True])
        .reset_index(drop=True)
    )


def summarize_positive_viral_species(
    viral_species_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Keep viral species observed among exact-reuse positives."""
    if viral_species_summary.empty:
        return pd.DataFrame(columns=REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS)

    positive_species = _positive_rows(viral_species_summary).rename(
        columns={"rows": "positive_count"}
    )
    return (
        positive_species.loc[:, REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS]
        .sort_values(
            ["positive_count", "viral_antigen_species"],
            ascending=[False, True],
        )
        .reset_index(drop=True)
    )


def build_baseline_leaderboard(baseline_metrics: pd.DataFrame) -> pd.DataFrame:
    """Rank baseline scores by average precision."""
    if baseline_metrics.empty:
        return pd.DataFrame(columns=REPORT_BASELINE_LEADERBOARD_COLUMNS)

    leaderboard = (
        baseline_metrics.sort_values(
            ["average_precision", "roc_auc", "score_name"],
            ascending=[False, False, True],
        )
        .reset_index(drop=True)
        .assign(rank=lambda df: range(1, len(df) + 1))
    )

    return leaderboard.loc[:, REPORT_BASELINE_LEADERBOARD_COLUMNS]


def _positive_rows(df: pd.DataFrame) -> pd.DataFrame:
    return df.loc[df["label"].astype(int).eq(1)]


def _label_row(df: pd.DataFrame, label: int) -> pd.Series:
    matches = df.loc[df["label"].astype(int).eq(label)]
    if matches.empty:
        return pd.Series(dtype=object)

    return matches.iloc[0]


def _optional_float(row: pd.Series, column: str) -> float | None:
    if row.empty or pd.isna(row[column]):
        return None

    return float(row[column])
