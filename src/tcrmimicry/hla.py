"""HLA normalization helpers."""

from __future__ import annotations

import re

_HLA_RE = re.compile(r"^(?:HLA[-_])?([A-Z0-9]+)\*?(\d{2}):?(\d{2})$")


def normalize_hla(value: str) -> str:
    """Normalize a class-I allele to strings like HLA-A*02:01."""
    text = value.strip().upper().replace("_", "-")
    match = _HLA_RE.match(text)
    if not match:
        raise ValueError(f"Could not normalize HLA allele: {value!r}")

    locus, field1, field2 = match.groups()
    return f"HLA-{locus}*{field1}:{field2}"

