"""Curated literature cross-reactivity tables."""

from __future__ import annotations

from collections.abc import Iterable

import pandas as pd

from tcrmimicry.schema import CROSSREACTIVE_PAIR_COLUMNS
from tcrmimicry.scoring import edit_distance, edit_similarity, identity_fraction

KNOWN_CROSSREACTIVE_PAIR_SCORE_COLUMNS = (
    *CROSSREACTIVE_PAIR_COLUMNS,
    "same_hla",
    "peptide_same_length",
    "peptide_length_delta",
    "peptide_identity",
    "peptide_edit_distance",
    "peptide_edit_similarity",
)

REQUIRED_TEXT_COLUMNS = (
    "pair_id",
    "tcr_id",
    "epitope_a",
    "hla_a",
    "epitope_b",
    "hla_b",
    "evidence",
    "reference",
)


def validate_known_crossreactive_pairs(pairs: pd.DataFrame) -> None:
    """Validate the hand-curated known cross-reactivity reference table."""
    missing = set(CROSSREACTIVE_PAIR_COLUMNS) - set(pairs.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    extra = set(pairs.columns) - set(CROSSREACTIVE_PAIR_COLUMNS)
    if extra:
        raise ValueError(f"Unexpected columns: {sorted(extra)}")

    duplicated = pairs["pair_id"].duplicated(keep=False)
    if duplicated.any():
        ids = sorted(pairs.loc[duplicated, "pair_id"].astype(str).unique())
        raise ValueError(f"Duplicate pair_id values: {ids}")

    labels = pd.to_numeric(pairs["label"], errors="raise")
    invalid_labels = labels.isna() | ~labels.isin([0, 1])
    if invalid_labels.any():
        found = sorted(pairs.loc[invalid_labels, "label"].astype(str).unique())
        raise ValueError(f"Labels must be 0 or 1, found: {found}")

    _require_nonempty(pairs, REQUIRED_TEXT_COLUMNS)


def score_known_crossreactive_pairs(pairs: pd.DataFrame) -> pd.DataFrame:
    """Add simple peptide and HLA similarity scores to curated cases."""
    validate_known_crossreactive_pairs(pairs)

    rows = []
    for row in pairs.to_dict("records"):
        left = _clean_peptide(row["epitope_a"])
        right = _clean_peptide(row["epitope_b"])
        same_length = len(left) == len(right)
        row_out = {column: row[column] for column in CROSSREACTIVE_PAIR_COLUMNS}
        row_out.update(
            {
                "same_hla": _clean_text(row["hla_a"]) == _clean_text(row["hla_b"]),
                "peptide_same_length": same_length,
                "peptide_length_delta": len(right) - len(left),
                "peptide_identity": (
                    identity_fraction(left, right) if same_length else None
                ),
                "peptide_edit_distance": edit_distance(left, right),
                "peptide_edit_similarity": edit_similarity(left, right),
            }
        )
        rows.append(row_out)

    return pd.DataFrame(rows, columns=KNOWN_CROSSREACTIVE_PAIR_SCORE_COLUMNS)


def _require_nonempty(pairs: pd.DataFrame, columns: Iterable[str]) -> None:
    for column in columns:
        empty = pairs[column].map(_clean_text).eq("")
        if empty.any():
            row_numbers = [index + 2 for index in pairs.index[empty].tolist()]
            raise ValueError(f"{column} is empty on TSV rows: {row_numbers}")


def _clean_peptide(value: object) -> str:
    return _clean_text(value).upper().replace(" ", "")


def _clean_text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
