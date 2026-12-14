"""enFoldX handoff tables for Boltz-prioritized TCR-pMHC candidates."""

from __future__ import annotations

from collections.abc import Sequence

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
