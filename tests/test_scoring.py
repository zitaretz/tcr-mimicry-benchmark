import pytest

from tcrmimicry.scoring import edit_distance, edit_similarity, identity_fraction


def test_identity_fraction_scores_equal_length_strings() -> None:
    assert identity_fraction("TQLARFFPI", "TQLARFFPI") == 1
    assert identity_fraction("TQLARFFPI", "TQLVRFFPI") == pytest.approx(8 / 9)
    assert identity_fraction("TQLARFFPI", "LLYDANYFL") == 0


def test_identity_fraction_rejects_unequal_or_empty_strings() -> None:
    with pytest.raises(ValueError, match="equal-length"):
        identity_fraction("TQLARFFPI", "TQLARFFPIV")

    with pytest.raises(ValueError, match="empty"):
        identity_fraction("", "")


def test_edit_distance_scores_substitutions_insertions_and_deletions() -> None:
    assert edit_distance("TQLARFFPI", "TQLARFFPI") == 0
    assert edit_distance("TQLARFFPI", "TQLVRFFPI") == 1
    assert edit_distance("TQLARFFPI", "TQLARFFPIV") == 1
    assert edit_distance("AA", "AAA") == 1


def test_edit_similarity_normalizes_by_longest_length() -> None:
    assert edit_similarity("TQLARFFPI", "TQLARFFPI") == 1
    assert edit_similarity("TQLARFFPI", "TQLARFFPIV") == 0.9
    assert edit_similarity("", "A") == 0

    with pytest.raises(ValueError, match="empty"):
        edit_similarity("", "")
