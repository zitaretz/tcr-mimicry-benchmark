"""Baseline peptide and TCR scoring functions."""

from __future__ import annotations


def identity_fraction(left: str, right: str) -> float:
    """Return position-wise identity for equal-length strings."""
    if len(left) != len(right):
        raise ValueError("Identity requires equal-length strings.")
    if not left:
        raise ValueError("Identity is undefined for empty strings.")

    return sum(a == b for a, b in zip(left, right)) / len(left)

