"""enFoldX handoff tables for Boltz-prioritized TCR-pMHC candidates."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import pandas as pd

ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS = (
    "evidence_rank",
    "support_call",
    "structure_selection_rank",
    "complex_kind",
    "selected_candidate_id",
    "model_candidate_id",
    "model_input_id",
    "complex_id",
    "batch_name",
    "boltz_run_name",
    "boltz_json",
    "target_context",
    "decoy_kind",
    "decoy_rank",
    "target_pmhc_candidate_id",
    "source_tcr_context",
    "target_pmhc_context",
    "source_tcr_model_input_id",
    "target_pmhc_model_input_id",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "source_tcr_label",
    "target_pmhc_label",
    "target_label",
    "hla",
    "peptide",
    "trav",
    "traj",
    "cdr3a",
    "trbv",
    "trbj",
    "cdr3b",
    "tcr_alpha_variable_sequence",
    "tcr_beta_variable_sequence",
    "hla_sequence",
    "b2m_sequence",
    "sequence_scope",
    "requires_stitchr",
    "enfoldx_ready",
    "blocked_reason",
)

ENFOLDX_STITCHR_COLUMNS = (
    "TCR_name",
    "TRAV",
    "TRAJ",
    "TRA_CDR3",
    "TRBV",
    "TRBJ",
    "TRB_CDR3",
    "TRAC",
    "TRBC",
    "TRA_leader",
    "TRB_leader",
    "Linker",
    "Link_order",
    "TRA_5_prime_seq",
    "TRA_3_prime_seq",
    "TRB_5_prime_seq",
    "TRB_3_prime_seq",
)

ENFOLDX_FULL_LENGTH_STATUS_COLUMNS = (
    *(
        column
        for column in ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS
        if column not in {"enfoldx_ready", "blocked_reason"}
    ),
    "TRA_aa",
    "TRB_aa",
    "M_aa",
    "tra_cdr3_in_tra",
    "trb_cdr3_in_trb",
    "full_length_tcr_ready",
    "enfoldx_ready",
    "blocked_reason",
)

ENFOLDX_COMPLEX_COLUMNS = (
    "complex_id",
    "TRA_aa",
    "TRA_CDR3",
    "TRB_aa",
    "TRB_CDR3",
    "M_aa",
    "peptide",
)

ENFOLDX_FULL_LENGTH_TCR_COLUMNS = (
    "TCR_name",
    "TRA_aa",
    "TRB_aa",
)

ENFOLDX_MSA_CHAIN_COLUMNS = (
    "ID",
    "SEQ",
)

ENFOLDX_FOLD_INPUT_STATUS_COLUMNS = (
    "complex_id",
    "fold_json",
    "alpha_msa_id",
    "beta_msa_id",
    "mhc_msa_id",
    "fold_input_ready",
    "blocked_reason",
)

DEFAULT_ENFOLDX_AF3_SEEDS = (1, 13, 17, 21, 42, 133, 177, 213, 315, 1001)


def build_enfoldx_top_boltz_manifest(
    evidence_atlas: pd.DataFrame,
    cross_dock_batches: Sequence[pd.DataFrame],
    decoy_batches: Sequence[pd.DataFrame],
    top_n: int = 4,
    include_decoys: bool = True,
) -> pd.DataFrame:
    """Package top structure-supported Boltz candidates for enFoldX follow-up."""
    if top_n <= 0:
        raise ValueError("top_n must be positive.")
    if evidence_atlas.empty:
        return pd.DataFrame(columns=ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS)

    top_candidates = _select_supported_candidates(evidence_atlas, top_n=top_n)
    if top_candidates.empty:
        return pd.DataFrame(columns=ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS)

    evidence_by_candidate = {
        str(row["candidate_id"]): row for row in top_candidates.to_dict("records")
    }
    candidate_ids = set(evidence_by_candidate)
    rows = _observed_rows(
        _concat_batches(cross_dock_batches),
        candidate_ids,
        evidence_by_candidate,
    )
    if include_decoys:
        rows.extend(
            _decoy_rows(
                _concat_batches(decoy_batches),
                candidate_ids,
                evidence_by_candidate,
            )
        )

    if not rows:
        return pd.DataFrame(columns=ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS)

    return (
        pd.DataFrame(rows, columns=ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS)
        .assign(
            _evidence_rank=lambda df: pd.to_numeric(df["evidence_rank"]),
            _complex_order=lambda df: df["complex_kind"].map(
                {"observed_cross_dock": 0, "wrong_pmhc_decoy": 1}
            ),
            _decoy_rank=lambda df: pd.to_numeric(
                df["decoy_rank"],
                errors="coerce",
            ).fillna(0),
        )
        .sort_values(
            [
                "_complex_order",
                "_evidence_rank",
                "target_context",
                "_decoy_rank",
                "model_input_id",
            ],
            kind="stable",
        )
        .drop(columns=["_evidence_rank", "_complex_order", "_decoy_rank"])
        .reset_index(drop=True)
    )


def build_enfoldx_stitchr_input(manifest: pd.DataFrame) -> pd.DataFrame:
    """Collapse an enFoldX manifest to one thimble/stitchr row per source TCR."""
    if manifest.empty:
        return pd.DataFrame(columns=ENFOLDX_STITCHR_COLUMNS)

    rows = []
    tcrs = (
        manifest.loc[
            :,
            [
                "source_tcr_model_input_id",
                "trav",
                "traj",
                "cdr3a",
                "trbv",
                "trbj",
                "cdr3b",
            ],
        ]
        .drop_duplicates()
        .sort_values("source_tcr_model_input_id")
    )
    for tcr in tcrs.to_dict("records"):
        rows.append(
            {
                "TCR_name": tcr["source_tcr_model_input_id"],
                "TRAV": tcr["trav"],
                "TRAJ": tcr["traj"],
                "TRA_CDR3": tcr["cdr3a"],
                "TRBV": tcr["trbv"],
                "TRBJ": tcr["trbj"],
                "TRB_CDR3": tcr["cdr3b"],
                "TRAC": "",
                "TRBC": "",
                "TRA_leader": "",
                "TRB_leader": "",
                "Linker": "",
                "Link_order": "",
                "TRA_5_prime_seq": "",
                "TRA_3_prime_seq": "",
                "TRB_5_prime_seq": "",
                "TRB_3_prime_seq": "",
            }
        )

    return pd.DataFrame(rows, columns=ENFOLDX_STITCHR_COLUMNS)


def build_enfoldx_full_length_status(
    manifest: pd.DataFrame,
    full_length_tcrs: pd.DataFrame,
    tcr_name_column: str = "TCR_name",
    tra_aa_column: str = "TRA_aa",
    trb_aa_column: str = "TRB_aa",
) -> pd.DataFrame:
    """Join stitched full-length TCR chains back onto the enFoldX manifest."""
    if manifest.empty:
        return pd.DataFrame(columns=ENFOLDX_FULL_LENGTH_STATUS_COLUMNS)

    tcrs_by_name = _full_length_tcrs_by_name(
        full_length_tcrs,
        tcr_name_column=tcr_name_column,
        tra_aa_column=tra_aa_column,
        trb_aa_column=trb_aa_column,
    )
    rows = []
    for complex_row in manifest.to_dict("records"):
        stitched = tcrs_by_name.get(_text(complex_row["source_tcr_model_input_id"]), {})
        rows.append(_full_length_status_row(complex_row, stitched))

    return pd.DataFrame(rows, columns=ENFOLDX_FULL_LENGTH_STATUS_COLUMNS)


def build_enfoldx_complex_csv(status: pd.DataFrame) -> pd.DataFrame:
    """Build the final enFoldX complex CSV from ready full-length rows."""
    if status.empty:
        return pd.DataFrame(columns=ENFOLDX_COMPLEX_COLUMNS)

    ready = status.loc[status["enfoldx_ready"].fillna(False)].copy()
    if ready.empty:
        return pd.DataFrame(columns=ENFOLDX_COMPLEX_COLUMNS)

    return pd.DataFrame(
        {
            "complex_id": ready["complex_id"],
            "TRA_aa": ready["TRA_aa"],
            "TRA_CDR3": ready["cdr3a"],
            "TRB_aa": ready["TRB_aa"],
            "TRB_CDR3": ready["cdr3b"],
            "M_aa": ready["M_aa"],
            "peptide": ready["peptide"],
        },
        columns=ENFOLDX_COMPLEX_COLUMNS,
    ).reset_index(drop=True)


def build_enfoldx_full_length_tcrs(
    thimble_output: pd.DataFrame,
    tcr_name_column: str = "TCR_name",
    tra_aa_column: str = "TRA_aa",
    trb_aa_column: str = "TRB_aa",
) -> pd.DataFrame:
    """Normalize thimble output to one full-length TRA/TRB row per TCR."""
    if thimble_output.empty:
        return pd.DataFrame(columns=ENFOLDX_FULL_LENGTH_TCR_COLUMNS)

    required = {tcr_name_column, tra_aa_column, trb_aa_column}
    missing = sorted(required - set(thimble_output.columns))
    if missing:
        raise ValueError(f"Missing thimble output columns: {', '.join(missing)}")

    full_length_tcrs = (
        thimble_output.rename(
            columns={
                tcr_name_column: "TCR_name",
                tra_aa_column: "TRA_aa",
                trb_aa_column: "TRB_aa",
            }
        )
        .loc[:, ENFOLDX_FULL_LENGTH_TCR_COLUMNS]
        .copy()
    )
    for column in ENFOLDX_FULL_LENGTH_TCR_COLUMNS:
        full_length_tcrs[column] = full_length_tcrs[column].map(_text)

    duplicate_names = sorted(
        full_length_tcrs.loc[
            full_length_tcrs["TCR_name"].duplicated(),
            "TCR_name",
        ].unique()
    )
    if duplicate_names:
        raise ValueError(
            "thimble output has duplicate TCR_name values: "
            + ", ".join(duplicate_names)
        )

    return full_length_tcrs


def build_thimble_command(
    stitchr_input_path: str | Path,
    thimble_output_path: str | Path,
    species: str = "HUMAN",
    receptor: str = "ab",
    executable: str = "thimble",
) -> list[str]:
    """Build the thimble command for full-length TCR reconstruction."""
    return [
        executable,
        "-in",
        str(stitchr_input_path),
        "-o",
        str(thimble_output_path),
        "-s",
        species,
        "-r",
        receptor,
    ]


def build_enfoldx_msa_chain_map(
    complexes: pd.DataFrame,
    tra_aa_column: str = "TRA_aa",
    trb_aa_column: str = "TRB_aa",
    mhc_aa_column: str = "M_aa",
    peptide_column: str = "peptide",
) -> pd.DataFrame:
    """Deduplicate enFoldX complex chains for the AlphaFold 3 MSA step."""
    if complexes.empty:
        return pd.DataFrame(columns=ENFOLDX_MSA_CHAIN_COLUMNS)

    required = {tra_aa_column, trb_aa_column, mhc_aa_column, peptide_column}
    missing = sorted(required - set(complexes.columns))
    if missing:
        raise ValueError(f"Missing enFoldX complex columns: {', '.join(missing)}")

    normalized = complexes.copy()
    for column in required:
        normalized[column] = normalized[column].map(_text)

    missing_values = sorted(
        column
        for column in required
        if normalized[column].eq("").any()
    )
    if missing_values:
        raise ValueError(
            "enFoldX complex columns contain empty values: "
            + ", ".join(missing_values)
        )

    rows = []
    for prefix, column in (
        ("alpha", tra_aa_column),
        ("beta", trb_aa_column),
        ("mhc", mhc_aa_column),
    ):
        for index, sequence in enumerate(normalized[column].drop_duplicates()):
            rows.append({"ID": f"{prefix}_{index}", "SEQ": sequence})

    return pd.DataFrame(rows, columns=ENFOLDX_MSA_CHAIN_COLUMNS)


def enfoldx_msa_af3_payload(chain_id: str, sequence: str) -> dict[str, object]:
    """Build the single-chain AF3 JSON used by the enFoldX MSA precompute."""
    return {
        "name": chain_id,
        "modelSeeds": [1],
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": sequence,
                }
            }
        ],
        "dialect": "alphafold3",
        "version": 1,
    }


def build_enfoldx_fold_input_status(
    complexes: pd.DataFrame,
    chain_map: pd.DataFrame,
    available_msa_ids: set[str] | frozenset[str],
) -> pd.DataFrame:
    """Report which enFoldX complex-fold JSONs can be built from AF3 MSA outputs."""
    if complexes.empty:
        return pd.DataFrame(columns=ENFOLDX_FOLD_INPUT_STATUS_COLUMNS)

    required = {"complex_id", "TRA_aa", "TRB_aa", "M_aa", "peptide"}
    missing = sorted(required - set(complexes.columns))
    if missing:
        raise ValueError(f"Missing enFoldX complex columns: {', '.join(missing)}")

    normalized = complexes.copy()
    for column in required:
        normalized[column] = normalized[column].map(_text)

    duplicate_complexes = sorted(
        normalized.loc[
            normalized["complex_id"].duplicated(),
            "complex_id",
        ].unique()
    )
    if duplicate_complexes:
        raise ValueError(
            "enFoldX fold inputs have duplicate complex_id values: "
            + ", ".join(duplicate_complexes)
        )

    chain_id_by_sequence = _enfoldx_msa_chain_id_by_sequence(chain_map)
    rows = [
        _fold_input_status_row(row, chain_id_by_sequence, available_msa_ids)
        for row in normalized.to_dict("records")
    ]
    return pd.DataFrame(rows, columns=ENFOLDX_FOLD_INPUT_STATUS_COLUMNS)


def enfoldx_fold_af3_payload(
    complex_row: pd.Series | dict[str, object],
    alpha_msa: dict[str, object],
    beta_msa: dict[str, object],
    mhc_msa: dict[str, object],
    model_seeds: Sequence[int] = DEFAULT_ENFOLDX_AF3_SEEDS,
) -> dict[str, object]:
    """Build a full TCR-pMHC AF3 fold JSON using precomputed enFoldX MSAs."""
    return {
        "name": _text(complex_row["complex_id"]),
        "modelSeeds": list(model_seeds),
        "sequences": [
            _fold_protein("A", complex_row["TRA_aa"], alpha_msa),
            _fold_protein("B", complex_row["TRB_aa"], beta_msa),
            _fold_protein("P", complex_row["peptide"]),
            _fold_protein("M", complex_row["M_aa"], mhc_msa),
        ],
        "dialect": "alphafold3",
        "version": 2,
    }


def _select_supported_candidates(evidence_atlas: pd.DataFrame, top_n: int) -> pd.DataFrame:
    return (
        evidence_atlas.loc[
            evidence_atlas["support_call"].eq("observed_beats_decoys")
        ]
        .copy()
        .assign(_evidence_rank=lambda df: pd.to_numeric(df["evidence_rank"]))
        .sort_values(["_evidence_rank", "candidate_id"])
        .drop_duplicates("candidate_id")
        .head(top_n)
        .drop(columns="_evidence_rank")
        .reset_index(drop=True)
    )


def _concat_batches(batches: Sequence[pd.DataFrame]) -> pd.DataFrame:
    nonempty = [batch for batch in batches if not batch.empty]
    if not nonempty:
        return pd.DataFrame()
    return pd.concat(nonempty, ignore_index=True).drop_duplicates("model_input_id")


def _full_length_tcrs_by_name(
    full_length_tcrs: pd.DataFrame,
    tcr_name_column: str,
    tra_aa_column: str,
    trb_aa_column: str,
) -> dict[str, dict[str, object]]:
    if full_length_tcrs.empty:
        return {}

    required = {tcr_name_column, tra_aa_column, trb_aa_column}
    missing = sorted(required - set(full_length_tcrs.columns))
    if missing:
        raise ValueError(f"Missing full-length TCR columns: {', '.join(missing)}")

    tcrs = full_length_tcrs.rename(
        columns={
            tcr_name_column: "TCR_name",
            tra_aa_column: "TRA_aa",
            trb_aa_column: "TRB_aa",
        },
    ).copy()
    for column in ("TCR_name", "TRA_aa", "TRB_aa"):
        tcrs[column] = tcrs[column].map(_text)

    duplicate_names = sorted(
        tcrs.loc[tcrs["TCR_name"].duplicated(), "TCR_name"].astype(str).unique()
    )
    if duplicate_names:
        raise ValueError(
            "Full-length TCR table has duplicate TCR_name values: "
            + ", ".join(duplicate_names)
        )

    return {
        _text(row["TCR_name"]): row
        for row in tcrs.loc[:, ["TCR_name", "TRA_aa", "TRB_aa"]].to_dict("records")
    }


def _full_length_status_row(
    row: dict[str, object],
    stitched: dict[str, object],
) -> dict[str, object]:
    tra_aa = _text(stitched.get("TRA_aa", ""))
    trb_aa = _text(stitched.get("TRB_aa", ""))
    tra_cdr3_in_tra = bool(tra_aa and _text(row["cdr3a"]) in tra_aa)
    trb_cdr3_in_trb = bool(trb_aa and _text(row["cdr3b"]) in trb_aa)
    ready = bool(tra_cdr3_in_tra and trb_cdr3_in_trb)

    out = {
        column: row[column]
        for column in ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS
        if column not in {"enfoldx_ready", "blocked_reason"}
    }
    out |= {
        "TRA_aa": tra_aa,
        "TRB_aa": trb_aa,
        "M_aa": row["hla_sequence"],
        "tra_cdr3_in_tra": tra_cdr3_in_tra,
        "trb_cdr3_in_trb": trb_cdr3_in_trb,
        "full_length_tcr_ready": bool(tra_aa and trb_aa),
        "enfoldx_ready": ready,
        "blocked_reason": _full_length_blocked_reason(
            tra_aa,
            trb_aa,
            tra_cdr3_in_tra,
            trb_cdr3_in_trb,
        ),
    }
    return out


def _full_length_blocked_reason(
    tra_aa: str,
    trb_aa: str,
    tra_cdr3_in_tra: bool,
    trb_cdr3_in_trb: bool,
) -> str:
    reasons = []
    if not tra_aa:
        reasons.append("missing full-length TRA")
    elif not tra_cdr3_in_tra:
        reasons.append("TRA_CDR3 absent from TRA_aa")

    if not trb_aa:
        reasons.append("missing full-length TRB")
    elif not trb_cdr3_in_trb:
        reasons.append("TRB_CDR3 absent from TRB_aa")

    return "; ".join(reasons)


def _text(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()


def _enfoldx_msa_chain_id_by_sequence(chain_map: pd.DataFrame) -> dict[str, str]:
    if chain_map.empty:
        return {}

    missing = sorted(set(ENFOLDX_MSA_CHAIN_COLUMNS) - set(chain_map.columns))
    if missing:
        raise ValueError(f"Missing enFoldX MSA chain-map columns: {', '.join(missing)}")

    normalized = chain_map.loc[:, ENFOLDX_MSA_CHAIN_COLUMNS].copy()
    for column in ENFOLDX_MSA_CHAIN_COLUMNS:
        normalized[column] = normalized[column].map(_text)

    duplicate_ids = sorted(
        normalized.loc[normalized["ID"].duplicated(), "ID"].unique()
    )
    if duplicate_ids:
        raise ValueError(
            "enFoldX MSA chain map has duplicate ID values: "
            + ", ".join(duplicate_ids)
        )

    duplicate_sequences = sorted(
        normalized.loc[normalized["SEQ"].duplicated(), "SEQ"].unique()
    )
    if duplicate_sequences:
        raise ValueError(
            "enFoldX MSA chain map has duplicate SEQ values: "
            + ", ".join(duplicate_sequences)
        )

    return {row["SEQ"]: row["ID"] for row in normalized.to_dict("records")}


def _fold_input_status_row(
    row: dict[str, object],
    chain_id_by_sequence: dict[str, str],
    available_msa_ids: set[str] | frozenset[str],
) -> dict[str, object]:
    alpha_msa_id = chain_id_by_sequence.get(row["TRA_aa"], "")
    beta_msa_id = chain_id_by_sequence.get(row["TRB_aa"], "")
    mhc_msa_id = chain_id_by_sequence.get(row["M_aa"], "")

    reasons = []
    for chain_label, sequence_column, msa_id in (
        ("alpha", "TRA_aa", alpha_msa_id),
        ("beta", "TRB_aa", beta_msa_id),
        ("MHC", "M_aa", mhc_msa_id),
    ):
        if not msa_id:
            reasons.append(f"{sequence_column} absent from chain map")
        elif msa_id not in available_msa_ids:
            reasons.append(f"missing {chain_label} MSA {msa_id}")

    return {
        "complex_id": row["complex_id"],
        "fold_json": f"{row['complex_id']}.json",
        "alpha_msa_id": alpha_msa_id,
        "beta_msa_id": beta_msa_id,
        "mhc_msa_id": mhc_msa_id,
        "fold_input_ready": not reasons,
        "blocked_reason": "; ".join(reasons),
    }


def _fold_protein(
    chain_id: str,
    sequence: object,
    msa: dict[str, object] | None = None,
) -> dict[str, dict[str, object]]:
    sequence = _text(sequence)
    if msa is None:
        unpaired_msa = ""
        templates = []
    else:
        msa_sequence = _text(msa.get("sequence", ""))
        if sequence != msa_sequence:
            raise ValueError(
                f"MSA sequence mismatch for chain {chain_id}: "
                f"expected {sequence}, got {msa_sequence}"
            )
        unpaired_msa = _text(msa.get("unpairedMsa", ""))
        templates = msa.get("templates", [])

    return {
        "protein": {
            "id": chain_id,
            "sequence": sequence,
            "modifications": [],
            "pairedMsa": "",
            "unpairedMsa": unpaired_msa,
            "templates": templates,
        }
    }


def _observed_rows(
    batch: pd.DataFrame,
    candidate_ids: set[str],
    evidence_by_candidate: dict[str, dict[str, object]],
) -> list[dict[str, object]]:
    if batch.empty:
        return []

    observed = batch.loc[batch["candidate_id"].isin(candidate_ids)]
    return [
        _manifest_row(
            row,
            evidence_by_candidate[str(row["candidate_id"])],
            complex_kind="observed_cross_dock",
            selected_candidate_id=str(row["candidate_id"]),
            model_candidate_id=str(row["candidate_id"]),
            decoy_kind="",
            decoy_rank="",
            target_pmhc_candidate_id="",
        )
        for row in observed.to_dict("records")
    ]


def _decoy_rows(
    batch: pd.DataFrame,
    candidate_ids: set[str],
    evidence_by_candidate: dict[str, dict[str, object]],
) -> list[dict[str, object]]:
    if batch.empty:
        return []

    decoys = batch.loc[batch["source_candidate_id"].isin(candidate_ids)]
    return [
        _manifest_row(
            row,
            evidence_by_candidate[str(row["source_candidate_id"])],
            complex_kind="wrong_pmhc_decoy",
            selected_candidate_id=str(row["source_candidate_id"]),
            model_candidate_id=str(row["candidate_id"]),
            decoy_kind=row["decoy_kind"],
            decoy_rank=row["decoy_rank"],
            target_pmhc_candidate_id=row["target_pmhc_candidate_id"],
        )
        for row in decoys.to_dict("records")
    ]


def _manifest_row(
    row: dict[str, object],
    evidence: dict[str, object],
    complex_kind: str,
    selected_candidate_id: str,
    model_candidate_id: str,
    decoy_kind: object,
    decoy_rank: object,
    target_pmhc_candidate_id: object,
) -> dict[str, object]:
    return {
        "evidence_rank": evidence["evidence_rank"],
        "support_call": evidence["support_call"],
        "structure_selection_rank": evidence["structure_selection_rank"],
        "complex_kind": complex_kind,
        "selected_candidate_id": selected_candidate_id,
        "model_candidate_id": model_candidate_id,
        "model_input_id": row["model_input_id"],
        "complex_id": row["model_input_id"],
        "batch_name": row["batch_name"],
        "boltz_run_name": row["boltz_run_name"],
        "boltz_json": row["boltz_json"],
        "target_context": row["target_context"],
        "decoy_kind": decoy_kind,
        "decoy_rank": decoy_rank,
        "target_pmhc_candidate_id": target_pmhc_candidate_id,
        "source_tcr_context": row["source_tcr_context"],
        "target_pmhc_context": row["target_pmhc_context"],
        "source_tcr_model_input_id": row["source_tcr_model_input_id"],
        "target_pmhc_model_input_id": row["target_pmhc_model_input_id"],
        "ls_clone_id": row["ls_clone_id"],
        "ls_epitope": row["ls_epitope"],
        "viral_antigen_species": row["viral_antigen_species"],
        "source_tcr_label": row["source_tcr_label"],
        "target_pmhc_label": row.get("target_pmhc_label", ""),
        "target_label": row["target_label"],
        "hla": row["hla"],
        "peptide": row["peptide"],
        "trav": row["trav"],
        "traj": row["traj"],
        "cdr3a": row["cdr3a"],
        "trbv": row["trbv"],
        "trbj": row["trbj"],
        "cdr3b": row["cdr3b"],
        "tcr_alpha_variable_sequence": row["tcr_alpha_variable_sequence"],
        "tcr_beta_variable_sequence": row["tcr_beta_variable_sequence"],
        "hla_sequence": row["hla_sequence"],
        "b2m_sequence": row["b2m_sequence"],
        "sequence_scope": "variable_domain",
        "requires_stitchr": True,
        "enfoldx_ready": False,
        "blocked_reason": "full-length TCR alpha/beta chains required",
    }
