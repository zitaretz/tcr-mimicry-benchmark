"""Small table readers used by scripts and notebooks."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def read_table(path: str | Path, **kwargs) -> pd.DataFrame:
    """Read a CSV, TSV, or XLSX table based on its filename."""
    path = Path(path)
    suffixes = "".join(path.suffixes)

    if suffixes.endswith((".tsv", ".tsv.gz")):
        return pd.read_csv(path, sep="\t", **kwargs)
    if suffixes.endswith((".csv", ".csv.gz")):
        return pd.read_csv(path, **kwargs)
    if suffixes.endswith(".xlsx"):
        return pd.read_excel(path, **kwargs)

    raise ValueError(f"Unsupported table format: {path}")

