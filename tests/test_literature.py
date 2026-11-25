import pandas as pd
import pytest

from tcrmimicry.literature import (
    KNOWN_CROSSREACTIVE_PAIR_SCORE_COLUMNS,
    score_known_crossreactive_pairs,
    validate_known_crossreactive_pairs,
)
from tcrmimicry.schema import CROSSREACTIVE_PAIR_COLUMNS


def test_score_known_crossreactive_pairs_adds_peptide_scores() -> None:
    scores = score_known_crossreactive_pairs(_pairs())

    assert list(scores.columns) == list(KNOWN_CROSSREACTIVE_PAIR_SCORE_COLUMNS)

    same_length = scores.iloc[0]
    assert bool(same_length["same_hla"]) is True
    assert bool(same_length["peptide_same_length"]) is True
    assert same_length["peptide_length_delta"] == 0
    assert same_length["peptide_identity"] == pytest.approx(8 / 9)
    assert same_length["peptide_edit_distance"] == 1
    assert same_length["peptide_edit_similarity"] == pytest.approx(8 / 9)

    longer_right = scores.iloc[1]
    assert bool(longer_right["peptide_same_length"]) is False
    assert longer_right["peptide_length_delta"] == 1
    assert pd.isna(longer_right["peptide_identity"])
    assert longer_right["peptide_edit_distance"] == 1
    assert longer_right["peptide_edit_similarity"] == pytest.approx(0.9)


def test_validate_known_crossreactive_pairs_rejects_missing_columns() -> None:
    pairs = _pairs().drop(columns=["reference"])

    with pytest.raises(ValueError, match="Missing required columns"):
        validate_known_crossreactive_pairs(pairs)


def test_validate_known_crossreactive_pairs_rejects_extra_columns() -> None:
    pairs = _pairs().assign(extra="nope")

    with pytest.raises(ValueError, match="Unexpected columns"):
        validate_known_crossreactive_pairs(pairs)


def test_validate_known_crossreactive_pairs_rejects_duplicate_pair_ids() -> None:
    pairs = _pairs()
    pairs.loc[1, "pair_id"] = pairs.loc[0, "pair_id"]

    with pytest.raises(ValueError, match="Duplicate pair_id"):
        validate_known_crossreactive_pairs(pairs)


def test_validate_known_crossreactive_pairs_rejects_nonbinary_labels() -> None:
    pairs = _pairs()
    pairs.loc[1, "label"] = 2

    with pytest.raises(ValueError, match="Labels must be 0 or 1"):
        validate_known_crossreactive_pairs(pairs)


def test_validate_known_crossreactive_pairs_rejects_fractional_labels() -> None:
    pairs = _pairs().astype({"label": object})
    pairs.loc[1, "label"] = 0.5

    with pytest.raises(ValueError, match="Labels must be 0 or 1"):
        validate_known_crossreactive_pairs(pairs)


def test_validate_known_crossreactive_pairs_rejects_empty_values() -> None:
    pairs = _pairs()
    pairs.loc[1, "epitope_b"] = ""

    with pytest.raises(ValueError, match="epitope_b is empty"):
        validate_known_crossreactive_pairs(pairs)


def test_known_crossreactive_pair_reference_table_is_valid() -> None:
    pairs = pd.read_csv(
        "data/references/known_crossreactive_pairs.tsv",
        sep="\t",
    )

    validate_known_crossreactive_pairs(pairs)

    assert list(pairs.columns) == list(CROSSREACTIVE_PAIR_COLUMNS)
    assert pairs["label"].astype(int).value_counts().to_dict() == {1: 3, 0: 1}


def _pairs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _pair(
                pair_id="same-length",
                epitope_a="TQLARFFPI",
                epitope_b="TQLVRFFPI",
            ),
            _pair(
                pair_id="longer-right",
                epitope_a="TQLARFFPI",
                epitope_b="TQLARFFPIV",
            ),
        ],
        columns=CROSSREACTIVE_PAIR_COLUMNS,
    )


def _pair(**kwargs: object) -> dict[str, object]:
    row = {
        "pair_id": "pair",
        "tcr_id": "tcr",
        "epitope_a": "TQLARFFPI",
        "hla_a": "HLA-A*02:01",
        "epitope_b": "TQLVRFFPI",
        "hla_b": "HLA-A*02:01",
        "label": 1,
        "evidence": "functional_cross_recognition",
        "reference": "PMID:1",
        "notes": "toy row",
    }
    row.update(kwargs)
    return row
