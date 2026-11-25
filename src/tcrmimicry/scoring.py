"""Baseline peptide and TCR scoring functions."""

from __future__ import annotations


def identity_fraction(left: str, right: str) -> float:
    """Return position-wise identity for equal-length strings."""
    if len(left) != len(right):
        raise ValueError("Identity requires equal-length strings.")
    if not left:
        raise ValueError("Identity is undefined for empty strings.")

    return sum(a == b for a, b in zip(left, right)) / len(left)


def edit_distance(left: str, right: str) -> int:
    """Return the Levenshtein edit distance between two strings."""
    if len(left) < len(right):
        left, right = right, left

    previous = list(range(len(right) + 1))
    for left_index, left_value in enumerate(left, start=1):
        current = [left_index]
        for right_index, right_value in enumerate(right, start=1):
            current.append(
                min(
                    previous[right_index] + 1,
                    current[right_index - 1] + 1,
                    previous[right_index - 1] + int(left_value != right_value),
                )
            )
        previous = current

    return previous[-1]


def edit_similarity(left: str, right: str) -> float:
    """Return 1 - edit distance divided by the longer string length."""
    denominator = max(len(left), len(right))
    if denominator == 0:
        raise ValueError("Edit similarity is undefined for two empty strings.")

    return 1 - edit_distance(left, right) / denominator

