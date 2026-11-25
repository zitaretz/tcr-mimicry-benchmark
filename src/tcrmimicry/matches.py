"""Build exact-match tables between cancer and viral TCR references."""

from __future__ import annotations

import hashlib

import pandas as pd

from tcrmimicry.tcr import normalize_cdr3, normalize_tcr_gene

LS_VIRAL_EXACT_MATCH_COLUMNS = (
    "match_id",
    "sequence_match_level",
    "hla_match",
    "cdr3a_match",
    "trav_match",
    "traj_match",
    "trbv_match",
    "trbj_match",
    "ls_clone_id",
    "ls_epitope",
    "ls_epitope_source",
    "ls_hla",
    "ls_cdr3a",
    "ls_trav",
    "ls_traj",
    "ls_cdr3b",
    "ls_trbv",
    "ls_trbj",
    "viral_source_db",
    "viral_source_record",
    "viral_complex_id",
    "viral_epitope",
    "viral_epitope_source",
    "viral_antigen_species",
    "viral_hla",
    "viral_mhc_a",
    "viral_mhc_b",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "viral_vdjdb_score",
    "viral_reference",
)

CDR3_COLUMNS = ("cdr3a", "cdr3b")
TCR_GENE_COLUMNS = ("trav", "traj", "trbv", "trbj")


def build_ls_viral_exact_matches(
    ls_manifest: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
) -> pd.DataFrame:
    """Find exact CDR3-beta matches between LS validated TCRs and viral TCRs."""
    ls = _prepare_ls_manifest(ls_manifest)
    viral = _prepare_viral_tcrs(viral_tcrs)
    merged = ls.merge(viral, on="match_cdr3b", how="inner")

    if merged.empty:
        return pd.DataFrame(columns=LS_VIRAL_EXACT_MATCH_COLUMNS)

    rows = []
    for row in merged.to_dict("records"):
        cdr3a_match = _shared_match(row["ls_cdr3a"], row["viral_cdr3a"])
        sequence_match_level = "paired_cdr3" if cdr3a_match else "cdr3b"
        match_id = _match_id(
            row["ls_clone_id"],
            row["viral_source_record"],
            sequence_match_level,
        )

        rows.append(
            {
                "match_id": match_id,
                "sequence_match_level": sequence_match_level,
                "hla_match": _shared_match(row["ls_hla"], row["viral_hla"]),
                "cdr3a_match": cdr3a_match,
                "trav_match": _shared_match(row["ls_trav"], row["viral_trav"]),
                "traj_match": _shared_match(row["ls_traj"], row["viral_traj"]),
                "trbv_match": _shared_match(row["ls_trbv"], row["viral_trbv"]),
                "trbj_match": _shared_match(row["ls_trbj"], row["viral_trbj"]),
                "ls_clone_id": row["ls_clone_id"],
                "ls_epitope": row["ls_epitope"],
                "ls_epitope_source": row["ls_epitope_source"],
                "ls_hla": row["ls_hla"],
                "ls_cdr3a": row["ls_cdr3a"],
                "ls_trav": row["ls_trav"],
                "ls_traj": row["ls_traj"],
                "ls_cdr3b": row["ls_cdr3b"],
                "ls_trbv": row["ls_trbv"],
                "ls_trbj": row["ls_trbj"],
                "viral_source_db": row["viral_source_db"],
                "viral_source_record": row["viral_source_record"],
                "viral_complex_id": row["viral_complex_id"],
                "viral_epitope": row["viral_epitope"],
                "viral_epitope_source": row["viral_epitope_source"],
                "viral_antigen_species": row["viral_antigen_species"],
                "viral_hla": row["viral_hla"],
                "viral_mhc_a": row["viral_mhc_a"],
                "viral_mhc_b": row["viral_mhc_b"],
                "viral_cdr3a": row["viral_cdr3a"],
                "viral_trav": row["viral_trav"],
                "viral_traj": row["viral_traj"],
                "viral_cdr3b": row["viral_cdr3b"],
                "viral_trbv": row["viral_trbv"],
                "viral_trbj": row["viral_trbj"],
                "viral_vdjdb_score": row["viral_vdjdb_score"],
                "viral_reference": row["viral_reference"],
            }
        )

    return (
        pd.DataFrame(rows, columns=LS_VIRAL_EXACT_MATCH_COLUMNS)
        .sort_values(["ls_clone_id", "viral_antigen_species", "viral_epitope"])
        .reset_index(drop=True)
    )


def _prepare_ls_manifest(df: pd.DataFrame) -> pd.DataFrame:
    ls = df.copy()
    _normalize_tcr_columns(ls)
    ls["match_cdr3b"] = ls["cdr3b"]

    return (
        ls.loc[ls["match_cdr3b"].ne("")]
        .rename(
            columns={
                "clone_id": "ls_clone_id",
                "epitope": "ls_epitope",
                "epitope_source": "ls_epitope_source",
                "hla": "ls_hla",
                "cdr3a": "ls_cdr3a",
                "trav": "ls_trav",
                "traj": "ls_traj",
                "cdr3b": "ls_cdr3b",
                "trbv": "ls_trbv",
                "trbj": "ls_trbj",
            }
        )
        .loc[
            :,
            [
                "match_cdr3b",
                "ls_clone_id",
                "ls_epitope",
                "ls_epitope_source",
                "ls_hla",
                "ls_cdr3a",
                "ls_trav",
                "ls_traj",
                "ls_cdr3b",
                "ls_trbv",
                "ls_trbj",
            ],
        ]
    )


def _prepare_viral_tcrs(df: pd.DataFrame) -> pd.DataFrame:
    viral = df.copy()
    _normalize_tcr_columns(viral)
    viral["match_cdr3b"] = viral["cdr3b"]

    return (
        viral.loc[viral["match_cdr3b"].ne("")]
        .rename(
            columns={
                "source_db": "viral_source_db",
                "source_record": "viral_source_record",
                "complex_id": "viral_complex_id",
                "epitope": "viral_epitope",
                "epitope_source": "viral_epitope_source",
                "antigen_species": "viral_antigen_species",
                "hla": "viral_hla",
                "mhc_a": "viral_mhc_a",
                "mhc_b": "viral_mhc_b",
                "cdr3a": "viral_cdr3a",
                "trav": "viral_trav",
                "traj": "viral_traj",
                "cdr3b": "viral_cdr3b",
                "trbv": "viral_trbv",
                "trbj": "viral_trbj",
                "vdjdb_score": "viral_vdjdb_score",
                "reference": "viral_reference",
            }
        )
        .loc[
            :,
            [
                "match_cdr3b",
                "viral_source_db",
                "viral_source_record",
                "viral_complex_id",
                "viral_epitope",
                "viral_epitope_source",
                "viral_antigen_species",
                "viral_hla",
                "viral_mhc_a",
                "viral_mhc_b",
                "viral_cdr3a",
                "viral_trav",
                "viral_traj",
                "viral_cdr3b",
                "viral_trbv",
                "viral_trbj",
                "viral_vdjdb_score",
                "viral_reference",
            ],
        ]
    )


def _normalize_tcr_columns(df: pd.DataFrame) -> None:
    for column in CDR3_COLUMNS:
        df[column] = df[column].map(_clean_cdr3)

    for column in TCR_GENE_COLUMNS:
        df[column] = df[column].map(_clean_tcr_gene)

    for column in df.columns.difference((*CDR3_COLUMNS, *TCR_GENE_COLUMNS)):
        df[column] = df[column].map(_text)


def _shared_match(left: str, right: str) -> bool:
    return bool(left and right and left == right)


def _match_id(ls_clone_id: str, viral_source_record: str, sequence_match_level: str) -> str:
    digest = hashlib.sha1(
        f"{ls_clone_id}|{viral_source_record}|{sequence_match_level}".encode()
    ).hexdigest()[:12]
    return f"ls_viral_exact:{digest}"


def _clean_cdr3(value: object) -> str:
    text = _text(value)
    return normalize_cdr3(text) if text else ""


def _clean_tcr_gene(value: object) -> str:
    text = _text(value)
    return normalize_tcr_gene(text) if text else ""


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
