"""TCR sequence normalization helpers."""

from __future__ import annotations


def normalize_cdr3(value: str) -> str:
    """Normalize a CDR3 amino-acid sequence for exact matching."""
    return value.strip().upper().replace(" ", "")


def normalize_tcr_gene(value: str) -> str:
    """Normalize a TCR V or J gene string without resolving alleles."""
    return value.strip().upper().replace("TCRBV", "TRBV").replace("TCRBJ", "TRBJ")

