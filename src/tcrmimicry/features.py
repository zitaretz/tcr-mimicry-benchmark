"""Feature tables for baseline scoring."""

from __future__ import annotations

import pandas as pd

from tcrmimicry.scoring import edit_distance, edit_similarity

BENCHMARK_FEATURE_ID_COLUMNS = (
    "example_id",
    "label",
    "example_type",
    "ls_clone_id",
    "ls_epitope",
    "ls_epitope_source",
    "ls_hla",
    "viral_source_db",
    "viral_source_record",
    "viral_antigen_species",
    "viral_hla",
)

BENCHMARK_FEATURE_VALUE_COLUMNS = (
    "hla_match",
    "trav_match",
    "traj_match",
    "trbv_match",
    "trbj_match",
    "cdr3a_pair_available",
    "ls_cdr3a_length",
    "viral_cdr3a_length",
    "cdr3a_length_delta",
    "cdr3a_edit_distance",
    "cdr3a_edit_similarity",
    "ls_cdr3b_length",
    "viral_cdr3b_length",
    "cdr3b_length_delta",
    "cdr3b_edit_distance",
    "cdr3b_edit_similarity",
    "ls_peptide_length",
    "viral_peptide_length",
    "peptide_same_length",
    "peptide_length_delta",
    "peptide_identity_available",
    "peptide_identity",
    "peptide_edit_distance",
    "peptide_edit_similarity",
)

BENCHMARK_FEATURE_COLUMNS = (
    *BENCHMARK_FEATURE_ID_COLUMNS,
    *BENCHMARK_FEATURE_VALUE_COLUMNS,
)


def build_benchmark_features(benchmark: pd.DataFrame) -> pd.DataFrame:
    """Build a numeric feature table from a labeled LS-vs-viral benchmark."""
    if benchmark.empty:
        return pd.DataFrame(columns=BENCHMARK_FEATURE_COLUMNS)

    rows = [_feature_row(row) for row in benchmark.to_dict("records")]
    return pd.DataFrame(rows, columns=BENCHMARK_FEATURE_COLUMNS)


def _feature_row(row: dict[str, object]) -> dict[str, object]:
    ls_cdr3a = _text(row["ls_cdr3a"])
    viral_cdr3a = _text(row["viral_cdr3a"])
    ls_cdr3b = _text(row["ls_cdr3b"])
    viral_cdr3b = _text(row["viral_cdr3b"])
    ls_peptide = _text(row["ls_peptide"])
    viral_peptide = _text(row["viral_peptide"])
    peptide_identity = _optional_float(row["peptide_identity"])

    return {
        "example_id": _text(row["example_id"]),
        "label": int(row["label"]),
        "example_type": _text(row["example_type"]),
        "ls_clone_id": _text(row["ls_clone_id"]),
        "ls_epitope": _text(row["ls_epitope"]),
        "ls_epitope_source": _text(row["ls_epitope_source"]),
        "ls_hla": _text(row["ls_hla"]),
        "viral_source_db": _text(row["viral_source_db"]),
        "viral_source_record": _text(row["viral_source_record"]),
        "viral_antigen_species": _text(row["viral_antigen_species"]),
        "viral_hla": _text(row["viral_hla"]),
        "hla_match": _bool_score(row["hla_match"]),
        "trav_match": _bool_score(row["trav_match"]),
        "traj_match": _bool_score(row["traj_match"]),
        "trbv_match": _bool_score(row["trbv_match"]),
        "trbj_match": _bool_score(row["trbj_match"]),
        "cdr3a_pair_available": int(bool(ls_cdr3a and viral_cdr3a)),
        "ls_cdr3a_length": len(ls_cdr3a),
        "viral_cdr3a_length": len(viral_cdr3a),
        "cdr3a_length_delta": len(viral_cdr3a) - len(ls_cdr3a),
        "cdr3a_edit_distance": edit_distance(ls_cdr3a, viral_cdr3a),
        "cdr3a_edit_similarity": _edit_similarity_or_zero(ls_cdr3a, viral_cdr3a),
        "ls_cdr3b_length": len(ls_cdr3b),
        "viral_cdr3b_length": len(viral_cdr3b),
        "cdr3b_length_delta": len(viral_cdr3b) - len(ls_cdr3b),
        "cdr3b_edit_distance": edit_distance(ls_cdr3b, viral_cdr3b),
        "cdr3b_edit_similarity": _edit_similarity_or_zero(ls_cdr3b, viral_cdr3b),
        "ls_peptide_length": len(ls_peptide),
        "viral_peptide_length": len(viral_peptide),
        "peptide_same_length": _bool_score(row["peptide_same_length"]),
        "peptide_length_delta": int(row["peptide_length_delta"]),
        "peptide_identity_available": int(peptide_identity is not None),
        "peptide_identity": peptide_identity or 0.0,
        "peptide_edit_distance": int(row["peptide_edit_distance"]),
        "peptide_edit_similarity": float(row["peptide_edit_similarity"]),
    }


def _edit_similarity_or_zero(left: str, right: str) -> float:
    if not left and not right:
        return 0.0

    return edit_similarity(left, right)


def _optional_float(value: object) -> float | None:
    if pd.isna(value) or _text(value) == "":
        return None

    return float(value)


def _bool_score(value: object) -> int:
    if pd.isna(value):
        return 0
    if isinstance(value, bool):
        return int(value)

    return int(str(value).strip().lower() in {"1", "true", "yes"})


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
