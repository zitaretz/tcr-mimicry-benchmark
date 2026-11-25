"""Summary tables for benchmark sanity checks."""

from __future__ import annotations

import pandas as pd

CLONE_SUMMARY_COLUMNS = (
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "positive_count",
    "control_count",
    "total_count",
    "positive_hla_match_count",
    "control_hla_match_count",
)

HLA_SUMMARY_COLUMNS = (
    "label",
    "example_type",
    "ls_hla",
    "viral_hla",
    "rows",
    "unique_ls_clones",
    "unique_viral_records",
)

VIRAL_SPECIES_SUMMARY_COLUMNS = (
    "label",
    "example_type",
    "viral_antigen_species",
    "rows",
    "unique_ls_clones",
    "unique_viral_peptides",
    "median_peptide_edit_similarity",
)

PEPTIDE_QUANTILE_COLUMNS = (
    "label",
    "example_type",
    "rows",
    "same_length_count",
    "peptide_edit_similarity_min",
    "peptide_edit_similarity_q25",
    "peptide_edit_similarity_median",
    "peptide_edit_similarity_q75",
    "peptide_edit_similarity_max",
    "peptide_identity_median",
)


def build_benchmark_summary(benchmark: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Build sanity-check summaries for a labeled LS-vs-viral benchmark."""
    return {
        "clone_summary": summarize_by_clone(benchmark),
        "hla_summary": summarize_by_hla(benchmark),
        "viral_species_summary": summarize_by_viral_species(benchmark),
        "peptide_quantiles": summarize_peptide_quantiles(benchmark),
    }


def summarize_by_clone(benchmark: pd.DataFrame) -> pd.DataFrame:
    """Count positive and control rows for each LS clone."""
    if benchmark.empty:
        return pd.DataFrame(columns=CLONE_SUMMARY_COLUMNS)

    base = (
        benchmark.groupby(["ls_clone_id", "ls_epitope", "ls_hla"], dropna=False)
        .agg(total_count=("example_id", "size"))
        .reset_index()
    )
    positives = _label_counts(benchmark, label=1, column="positive_count")
    controls = _label_counts(benchmark, label=0, column="control_count")
    positive_hla = _label_hla_counts(
        benchmark,
        label=1,
        column="positive_hla_match_count",
    )
    control_hla = _label_hla_counts(
        benchmark,
        label=0,
        column="control_hla_match_count",
    )

    summary = base
    for counts in (positives, controls, positive_hla, control_hla):
        summary = summary.merge(counts, on="ls_clone_id", how="left")

    count_columns = [
        "positive_count",
        "control_count",
        "positive_hla_match_count",
        "control_hla_match_count",
    ]
    summary[count_columns] = summary[count_columns].fillna(0).astype(int)

    return summary.loc[:, CLONE_SUMMARY_COLUMNS].sort_values("ls_clone_id").reset_index(
        drop=True
    )


def summarize_by_hla(benchmark: pd.DataFrame) -> pd.DataFrame:
    """Count benchmark examples by label and LS/viral HLA pair."""
    if benchmark.empty:
        return pd.DataFrame(columns=HLA_SUMMARY_COLUMNS)

    return (
        benchmark.groupby(["label", "example_type", "ls_hla", "viral_hla"], dropna=False)
        .agg(
            rows=("example_id", "size"),
            unique_ls_clones=("ls_clone_id", "nunique"),
            unique_viral_records=("viral_source_record", "nunique"),
        )
        .reset_index()
        .loc[:, HLA_SUMMARY_COLUMNS]
        .sort_values(["label", "ls_hla", "viral_hla"], ascending=[False, True, True])
        .reset_index(drop=True)
    )


def summarize_by_viral_species(benchmark: pd.DataFrame) -> pd.DataFrame:
    """Count benchmark examples by label and viral antigen species."""
    if benchmark.empty:
        return pd.DataFrame(columns=VIRAL_SPECIES_SUMMARY_COLUMNS)

    return (
        benchmark.groupby(["label", "example_type", "viral_antigen_species"], dropna=False)
        .agg(
            rows=("example_id", "size"),
            unique_ls_clones=("ls_clone_id", "nunique"),
            unique_viral_peptides=("viral_peptide", "nunique"),
            median_peptide_edit_similarity=("peptide_edit_similarity", "median"),
        )
        .reset_index()
        .loc[:, VIRAL_SPECIES_SUMMARY_COLUMNS]
        .sort_values(["label", "rows"], ascending=[False, False])
        .reset_index(drop=True)
    )


def summarize_peptide_quantiles(benchmark: pd.DataFrame) -> pd.DataFrame:
    """Summarize peptide score distributions by label."""
    rows = []
    for (label, example_type), group in benchmark.groupby(
        ["label", "example_type"],
        dropna=False,
    ):
        edit_similarity = pd.to_numeric(
            group["peptide_edit_similarity"],
            errors="coerce",
        ).dropna()
        identity = pd.to_numeric(group["peptide_identity"], errors="coerce").dropna()

        rows.append(
            {
                "label": label,
                "example_type": example_type,
                "rows": len(group),
                "same_length_count": int(group["peptide_same_length"].map(_bool).sum()),
                "peptide_edit_similarity_min": _quantile(edit_similarity, 0),
                "peptide_edit_similarity_q25": _quantile(edit_similarity, 0.25),
                "peptide_edit_similarity_median": _quantile(edit_similarity, 0.5),
                "peptide_edit_similarity_q75": _quantile(edit_similarity, 0.75),
                "peptide_edit_similarity_max": _quantile(edit_similarity, 1),
                "peptide_identity_median": _quantile(identity, 0.5),
            }
        )

    if not rows:
        return pd.DataFrame(columns=PEPTIDE_QUANTILE_COLUMNS)

    return (
        pd.DataFrame(rows, columns=PEPTIDE_QUANTILE_COLUMNS)
        .sort_values("label", ascending=False)
        .reset_index(drop=True)
    )


def _label_counts(benchmark: pd.DataFrame, label: int, column: str) -> pd.DataFrame:
    return (
        benchmark.loc[benchmark["label"].eq(label)]
        .groupby("ls_clone_id", dropna=False)
        .size()
        .rename(column)
        .reset_index()
    )


def _label_hla_counts(benchmark: pd.DataFrame, label: int, column: str) -> pd.DataFrame:
    return (
        benchmark.loc[benchmark["label"].eq(label) & benchmark["hla_match"].map(_bool)]
        .groupby("ls_clone_id", dropna=False)
        .size()
        .rename(column)
        .reset_index()
    )


def _quantile(values: pd.Series, quantile: float) -> float | None:
    if values.empty:
        return None

    return float(values.quantile(quantile))


def _bool(value: object) -> bool:
    if pd.isna(value):
        return False
    if isinstance(value, bool):
        return value

    return str(value).strip().lower() in {"1", "true", "yes"}
