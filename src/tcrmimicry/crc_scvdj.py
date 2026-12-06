"""Generic colorectal cancer single-cell VDJ overlap helpers."""

from __future__ import annotations

import pandas as pd

from tcrmimicry.mmrd_crc import (
    MMRD_CRC_BETA_MATCH_KEY_COLUMNS,
    build_mmrd_crc_beta_group_atlas,
    normalize_adaptive_tcr_gene,
)
from tcrmimicry.tcr import normalize_cdr3

CRC_SCTCR_COLUMNS = (
    "sample_id",
    "patient_id",
    "tissue_code",
    "tissue",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "clone_state",
    "cell_count",
)

CRC_SCTCR_SAMPLE_COLUMNS = (
    "sample_id",
    "patient_id",
    "tissue_code",
    "tissue",
    "cell_count",
)

CRC_SCTCR_LS_VIRAL_OVERLAP_COLUMNS = (
    "sample_id",
    "patient_id",
    "tissue_code",
    "tissue",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "clone_state",
    "beta_group_id",
    "epitope_id",
    "hla",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "best_viral_antigen_species",
    "best_viral_epitope",
    "cell_count",
)

CRC_SCTCR_LS_VIRAL_SUMMARY_COLUMNS = (
    "beta_group_id",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "best_viral_antigen_species",
    "best_viral_epitope",
    "crc_gse164522_cell_count",
    "crc_gse164522_sample_count",
    "crc_gse164522_patient_count",
    "crc_gse164522_tissue_count",
    "crc_gse164522_tissues",
    "crc_gse164522_sample_ids",
)


def normalize_gse164522_vdj(table: pd.DataFrame) -> pd.DataFrame:
    """Normalize the public GSE164522 final paired TRA/TRB VDJ table."""
    if table.empty:
        return pd.DataFrame(columns=CRC_SCTCR_COLUMNS)

    rows = []
    for row in table.to_dict("records"):
        if not _is_true(row.get("productive_a")) or not _is_true(row.get("productive_b")):
            continue
        if _text(row.get("chain_a")).upper() != "TRA" or _text(row.get("chain_b")).upper() != "TRB":
            continue

        patient_id = _first_text(row, ("Patient_a", "Patient_b"))
        tissue_code = _first_text(row, ("TISSUE_a", "TISSUE_b")).upper()
        tissue = _first_text(row, ("TISSUE", "TISSUE_a", "TISSUE_b"))
        cdr3b = _first_text(row, ("cdr3_b", "cdr3b"))
        trbv = _first_text(row, ("v_gene_b", "trbv"))
        trbj = _first_text(row, ("j_gene_b", "trbj"))
        cdr3a = _first_text(row, ("cdr3_a", "cdr3a"))
        trav = _first_text(row, ("v_gene_a", "trav"))
        traj = _first_text(row, ("j_gene_a", "traj"))
        if not all((patient_id, tissue_code, cdr3a, trav, traj, cdr3b, trbv, trbj)):
            continue

        rows.append(
            {
                "sample_id": f"{patient_id}_{tissue_code}",
                "patient_id": patient_id,
                "tissue_code": tissue_code,
                "tissue": tissue,
                "cdr3a": normalize_cdr3(cdr3a),
                "trav": normalize_adaptive_tcr_gene(trav),
                "traj": normalize_adaptive_tcr_gene(traj),
                "cdr3b": normalize_cdr3(cdr3b),
                "trbv": normalize_adaptive_tcr_gene(trbv),
                "trbj": normalize_adaptive_tcr_gene(trbj),
                "clone_state": _text(row.get("clone_state")),
                "cell_count": 1,
            }
        )

    cells = pd.DataFrame(rows, columns=CRC_SCTCR_COLUMNS)
    if cells.empty:
        return cells

    group_columns = [column for column in CRC_SCTCR_COLUMNS if column != "cell_count"]
    return (
        cells.groupby(group_columns, as_index=False)
        .agg(cell_count=("cell_count", "sum"))
        .sort_values(["sample_id", "cdr3b", "trbv", "trbj", "cdr3a"])
        .reset_index(drop=True)
        .loc[:, CRC_SCTCR_COLUMNS]
    )


def build_crc_sctcr_sample_summary(cells: pd.DataFrame) -> pd.DataFrame:
    """Count paired T cells by GSE164522 patient and tissue sample."""
    cells = _normalize_cells(cells)
    if cells.empty:
        return pd.DataFrame(columns=CRC_SCTCR_SAMPLE_COLUMNS)

    return (
        cells.groupby(["sample_id", "patient_id", "tissue_code", "tissue"], as_index=False)
        .agg(cell_count=("cell_count", "sum"))
        .sort_values(["patient_id", "tissue_code"])
        .reset_index(drop=True)
        .loc[:, CRC_SCTCR_SAMPLE_COLUMNS]
    )


def build_crc_sctcr_ls_viral_overlap(
    cells: pd.DataFrame,
    beta_groups: pd.DataFrame,
) -> pd.DataFrame:
    """Find exact GSE164522 single-cell beta overlaps with recurrent LS beta groups."""
    cells = _normalize_cells(cells)
    atlas = build_mmrd_crc_beta_group_atlas(beta_groups)
    if cells.empty or atlas.empty:
        return pd.DataFrame(columns=CRC_SCTCR_LS_VIRAL_OVERLAP_COLUMNS)

    overlap = cells.merge(atlas, on=list(MMRD_CRC_BETA_MATCH_KEY_COLUMNS), how="inner")
    if overlap.empty:
        return pd.DataFrame(columns=CRC_SCTCR_LS_VIRAL_OVERLAP_COLUMNS)

    return (
        overlap.loc[:, CRC_SCTCR_LS_VIRAL_OVERLAP_COLUMNS]
        .sort_values(["sample_id", "epitope_id", "cdr3b", "cdr3a"])
        .reset_index(drop=True)
    )


def build_crc_sctcr_ls_viral_summary(
    beta_groups: pd.DataFrame,
    overlap: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize GSE164522 support for each recurrent LS beta group."""
    atlas = build_mmrd_crc_beta_group_atlas(beta_groups)
    if atlas.empty:
        return pd.DataFrame(columns=CRC_SCTCR_LS_VIRAL_SUMMARY_COLUMNS)

    if overlap.empty:
        summary = atlas.assign(
            crc_gse164522_cell_count=0,
            crc_gse164522_sample_count=0,
            crc_gse164522_patient_count=0,
            crc_gse164522_tissue_count=0,
            crc_gse164522_tissues="",
            crc_gse164522_sample_ids="",
        )
    else:
        grouped = (
            overlap.groupby("beta_group_id", as_index=False)
            .agg(
                crc_gse164522_cell_count=("cell_count", "sum"),
                crc_gse164522_sample_count=("sample_id", "nunique"),
                crc_gse164522_patient_count=("patient_id", "nunique"),
                crc_gse164522_tissue_count=("tissue", "nunique"),
                crc_gse164522_tissues=("tissue", _join_unique),
                crc_gse164522_sample_ids=("sample_id", _join_unique),
            )
            .astype(
                {
                    "crc_gse164522_cell_count": "int64",
                    "crc_gse164522_sample_count": "int64",
                    "crc_gse164522_patient_count": "int64",
                    "crc_gse164522_tissue_count": "int64",
                }
            )
        )
        summary = atlas.merge(grouped, on="beta_group_id", how="left")
        for column in (
            "crc_gse164522_cell_count",
            "crc_gse164522_sample_count",
            "crc_gse164522_patient_count",
            "crc_gse164522_tissue_count",
        ):
            summary[column] = summary[column].fillna(0).astype(int)
        for column in ("crc_gse164522_tissues", "crc_gse164522_sample_ids"):
            summary[column] = summary[column].fillna("")

    return (
        summary.loc[:, CRC_SCTCR_LS_VIRAL_SUMMARY_COLUMNS]
        .sort_values(
            ["crc_gse164522_patient_count", "crc_gse164522_cell_count", "epitope_id", "cdr3b"],
            ascending=[False, False, True, True],
        )
        .reset_index(drop=True)
    )


def _normalize_cells(cells: pd.DataFrame) -> pd.DataFrame:
    if cells.empty:
        return pd.DataFrame(columns=CRC_SCTCR_COLUMNS)

    table = cells.loc[:, CRC_SCTCR_COLUMNS].copy()
    for column in ("sample_id", "patient_id", "tissue_code", "tissue", "clone_state"):
        table[column] = table[column].map(_text)
    for column in ("cdr3a", "cdr3b"):
        table[column] = table[column].map(lambda value: normalize_cdr3(_text(value)))
    for column in ("trav", "traj", "trbv", "trbj"):
        table[column] = table[column].map(normalize_adaptive_tcr_gene)
    table["cell_count"] = pd.to_numeric(table["cell_count"], errors="coerce").fillna(0).astype(int)

    required = ("sample_id", "patient_id", "tissue_code", "tissue", "cdr3b", "trbv", "trbj")
    return table.loc[table.loc[:, required].ne("").all(axis=1)].reset_index(drop=True)


def _first_text(row: dict[str, object], names: tuple[str, ...]) -> str:
    for name in names:
        text = _text(row.get(name))
        if text:
            return text
    return ""


def _is_true(value: object) -> bool:
    if isinstance(value, bool):
        return value
    return _text(value).lower() in {"true", "1", "yes", "y"}


def _join_unique(values: pd.Series) -> str:
    return ",".join(sorted(values.dropna().map(str).unique()))


def _text(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()
