"""Readiness checks for structural modeling handoffs."""

from __future__ import annotations

import pandas as pd

STRUCTURE_READINESS_COLUMNS = (
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "viral_epitope",
    "viral_hla",
    "same_hla",
    "chain_context_level",
    "has_ls_paired_cdr3",
    "has_viral_paired_cdr3",
    "has_ls_tcr_gene_calls",
    "has_viral_tcr_gene_calls",
    "has_pmhc_names",
    "has_full_tcr_sequences",
    "has_hla_sequence",
    "tcr_pmhc_model_ready",
    "missing_inputs",
)


def build_structure_readiness(candidate_shortlist: pd.DataFrame) -> pd.DataFrame:
    """Report what is still missing before TCR-pMHC structure modeling."""
    if candidate_shortlist.empty:
        return pd.DataFrame(columns=STRUCTURE_READINESS_COLUMNS)

    rows = [
        _structure_readiness_row(row)
        for row in candidate_shortlist.to_dict("records")
    ]

    return (
        pd.DataFrame(rows, columns=STRUCTURE_READINESS_COLUMNS)
        .sort_values(["triage_score", "candidate_id"], ascending=[False, True])
        .reset_index(drop=True)
    )


def _structure_readiness_row(row: dict[str, object]) -> dict[str, object]:
    same_hla = _bool(row["same_hla"])
    has_ls_paired_cdr3 = _has_all(row, ("ls_cdr3a", "ls_cdr3b"))
    has_viral_paired_cdr3 = _has_all(row, ("viral_cdr3a", "viral_cdr3b"))
    has_ls_tcr_gene_calls = _has_all(
        row,
        ("ls_trav", "ls_traj", "ls_trbv", "ls_trbj"),
    )
    has_viral_tcr_gene_calls = _has_all(
        row,
        ("viral_trav", "viral_traj", "viral_trbv", "viral_trbj"),
    )
    has_pmhc_names = same_hla and _has_all(
        row,
        ("ls_hla", "ls_peptide", "viral_hla", "viral_epitope"),
    )

    has_full_tcr_sequences = False
    has_hla_sequence = False
    tcr_pmhc_model_ready = (
        has_full_tcr_sequences and has_hla_sequence and has_pmhc_names
    )

    return {
        "candidate_id": row["candidate_id"],
        "candidate_tier": row["candidate_tier"],
        "triage_score": int(row["triage_score"]),
        "ls_clone_id": row["ls_clone_id"],
        "ls_epitope": row["ls_epitope"],
        "viral_antigen_species": row["viral_antigen_species"],
        "viral_epitope": row["viral_epitope"],
        "viral_hla": row["viral_hla"],
        "same_hla": same_hla,
        "chain_context_level": _chain_context_level(
            has_ls_paired_cdr3=has_ls_paired_cdr3,
            has_viral_paired_cdr3=has_viral_paired_cdr3,
            has_ls_tcr_gene_calls=has_ls_tcr_gene_calls,
            has_viral_tcr_gene_calls=has_viral_tcr_gene_calls,
        ),
        "has_ls_paired_cdr3": has_ls_paired_cdr3,
        "has_viral_paired_cdr3": has_viral_paired_cdr3,
        "has_ls_tcr_gene_calls": has_ls_tcr_gene_calls,
        "has_viral_tcr_gene_calls": has_viral_tcr_gene_calls,
        "has_pmhc_names": has_pmhc_names,
        "has_full_tcr_sequences": has_full_tcr_sequences,
        "has_hla_sequence": has_hla_sequence,
        "tcr_pmhc_model_ready": tcr_pmhc_model_ready,
        "missing_inputs": _missing_inputs(
            same_hla=same_hla,
            has_ls_paired_cdr3=has_ls_paired_cdr3,
            has_viral_paired_cdr3=has_viral_paired_cdr3,
            has_ls_tcr_gene_calls=has_ls_tcr_gene_calls,
            has_viral_tcr_gene_calls=has_viral_tcr_gene_calls,
            has_full_tcr_sequences=has_full_tcr_sequences,
            has_hla_sequence=has_hla_sequence,
        ),
    }


def _chain_context_level(
    has_ls_paired_cdr3: bool,
    has_viral_paired_cdr3: bool,
    has_ls_tcr_gene_calls: bool,
    has_viral_tcr_gene_calls: bool,
) -> str:
    if (
        has_ls_paired_cdr3
        and has_viral_paired_cdr3
        and has_ls_tcr_gene_calls
        and has_viral_tcr_gene_calls
    ):
        return "paired_cdr3_with_vj"

    if has_ls_paired_cdr3 and has_viral_paired_cdr3:
        return "paired_cdr3"

    return "beta_cdr3"


def _missing_inputs(
    same_hla: bool,
    has_ls_paired_cdr3: bool,
    has_viral_paired_cdr3: bool,
    has_ls_tcr_gene_calls: bool,
    has_viral_tcr_gene_calls: bool,
    has_full_tcr_sequences: bool,
    has_hla_sequence: bool,
) -> str:
    missing = []
    if not same_hla:
        missing.append("same HLA viral reference")
    if not has_ls_paired_cdr3:
        missing.append("LS paired CDR3-alpha/beta")
    if not has_viral_paired_cdr3:
        missing.append("viral paired CDR3-alpha/beta")
    if not has_ls_tcr_gene_calls:
        missing.append("LS alpha/beta V/J gene calls")
    if not has_viral_tcr_gene_calls:
        missing.append("viral alpha/beta V/J gene calls")
    if not has_full_tcr_sequences:
        missing.append("full alpha/beta variable-domain sequences")
    if not has_hla_sequence:
        missing.append("HLA protein sequence")

    return "; ".join(missing)


def _has_all(row: dict[str, object], columns: tuple[str, ...]) -> bool:
    return all(_text(row[column]) for column in columns)


def _bool(value: object) -> bool:
    if pd.isna(value):
        return False
    if isinstance(value, bool):
        return value

    return str(value).strip().lower() in {"1", "true", "yes"}


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
