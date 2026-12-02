"""Readiness checks for structural modeling handoffs."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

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

STRUCTURE_MODEL_PLAN_COLUMNS = (
    "model_id",
    "candidate_id",
    "target_context",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "viral_epitope",
    "same_hla",
    "target_label",
    "peptide",
    "hla",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "tcr_alpha_variable_sequence",
    "tcr_beta_variable_sequence",
    "hla_sequence",
    "b2m_sequence",
    "has_paired_cdr3",
    "has_tcr_gene_calls",
    "has_pmhc_names",
    "has_full_tcr_sequences",
    "has_hla_sequence",
    "has_b2m_sequence",
    "tcr_pmhc_model_ready",
    "missing_inputs",
)

STRUCTURE_MODEL_INPUT_COLUMNS = (
    "model_id",
    "model_input_id",
    "candidate_id",
    "target_context",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "target_label",
    "peptide",
    "hla",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "model_input_status",
    "missing_inputs",
    "alphafold3_json",
    "multichain_fasta",
    "tcr_alpha_variable_sequence",
    "tcr_beta_variable_sequence",
    "hla_sequence",
    "b2m_sequence",
)

BOLTZ_STRUCTURE_BATCH_COLUMNS = (
    "selection_rank",
    "batch_name",
    "model_input_id",
    "model_id",
    "candidate_id",
    "target_context",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "target_label",
    "peptide",
    "hla",
    "boltz_run_name",
    "boltz_json",
    "alphafold3_json",
    "multichain_fasta",
)

DENG_PRIORITY_BOLTZ_BATCH_COLUMNS = (
    "selection_rank",
    "structure_priority_rank",
    "priority_tier",
    "structure_priority_score",
    "priority_reason",
    "sample_count",
    "hla_compatible_match_rows",
    "beta_group_id",
    "batch_name",
    "model_input_id",
    "model_id",
    "candidate_id",
    "target_context",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "target_label",
    "peptide",
    "hla",
    "boltz_run_name",
    "boltz_json",
    "alphafold3_json",
    "multichain_fasta",
)

BOLTZ_CROSS_DOCK_BATCH_COLUMNS = (
    "selection_rank",
    "batch_name",
    "model_input_id",
    "model_id",
    "candidate_id",
    "target_context",
    "source_tcr_context",
    "target_pmhc_context",
    "source_tcr_model_input_id",
    "target_pmhc_model_input_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "source_tcr_label",
    "target_label",
    "peptide",
    "hla",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "tcr_alpha_variable_sequence",
    "tcr_beta_variable_sequence",
    "hla_sequence",
    "b2m_sequence",
    "boltz_run_name",
    "boltz_json",
)

BOLTZ_DECOY_BATCH_COLUMNS = (
    "selection_rank",
    "decoy_rank",
    "batch_name",
    "model_input_id",
    "model_id",
    "candidate_id",
    "decoy_kind",
    "source_candidate_id",
    "target_pmhc_candidate_id",
    "target_context",
    "source_tcr_context",
    "target_pmhc_context",
    "source_tcr_model_input_id",
    "target_pmhc_model_input_id",
    "candidate_tier",
    "triage_score",
    "source_candidate_tier",
    "source_triage_score",
    "target_candidate_tier",
    "target_triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "source_tcr_label",
    "target_pmhc_label",
    "target_label",
    "peptide",
    "hla",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "tcr_alpha_variable_sequence",
    "tcr_beta_variable_sequence",
    "hla_sequence",
    "b2m_sequence",
    "boltz_run_name",
    "boltz_json",
)

BOLTZ_DECOY_SUBMIT_BATCH_COLUMNS = (
    "submit_rank",
    *BOLTZ_DECOY_BATCH_COLUMNS,
)

DENG_PRIORITY_BOLTZ_DECOY_PAIR_COLUMNS = (
    "selection_rank",
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "ls_model_input_id",
    "viral_model_input_id",
)

BOLTZ_RUN_SUMMARY_COLUMNS = (
    "selection_rank",
    "batch_name",
    "model_input_id",
    "model_id",
    "candidate_id",
    "target_context",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "target_label",
    "peptide",
    "hla",
    "boltz_run_name",
    "download_status",
    "boltz_status",
    "job_id",
    "model",
    "version",
    "workspace_id",
    "created_at",
    "started_at",
    "completed_at",
    "expires_at",
    "error",
    "structure_confidence",
    "ptm",
    "iptm",
    "protein_iptm",
    "complex_plddt",
    "complex_iplddt",
    "complex_pde",
    "complex_ipde",
    "run_dir",
    "run_json",
    "metrics_json",
    "predicted_cif",
    "pae_npz",
)

DENG_PRIORITY_BOLTZ_RUN_SUMMARY_PREFIX_COLUMNS = (
    "structure_priority_rank",
    "priority_tier",
    "structure_priority_score",
    "priority_reason",
    "sample_count",
    "hla_compatible_match_rows",
    "beta_group_id",
)

DENG_PRIORITY_BOLTZ_RUN_SUMMARY_COLUMNS = (
    *DENG_PRIORITY_BOLTZ_RUN_SUMMARY_PREFIX_COLUMNS,
    *BOLTZ_RUN_SUMMARY_COLUMNS,
)

BOLTZ_DECOY_RUN_SUMMARY_PREFIX_COLUMNS = (
    "submit_rank",
    "decoy_rank",
    "decoy_kind",
    "source_candidate_id",
    "target_pmhc_candidate_id",
    "source_tcr_context",
    "target_pmhc_context",
    "source_tcr_model_input_id",
    "target_pmhc_model_input_id",
    "source_candidate_tier",
    "source_triage_score",
    "target_candidate_tier",
    "target_triage_score",
    "source_tcr_label",
    "target_pmhc_label",
)

BOLTZ_DECOY_RUN_SUMMARY_COLUMNS = (
    *BOLTZ_DECOY_RUN_SUMMARY_PREFIX_COLUMNS,
    *BOLTZ_RUN_SUMMARY_COLUMNS,
)

BOLTZ_METRIC_COLUMNS = (
    "structure_confidence",
    "ptm",
    "iptm",
    "protein_iptm",
    "complex_plddt",
    "complex_iplddt",
    "complex_pde",
    "complex_ipde",
)

MODEL_CONTEXT_ORDER = {
    "ls": 0,
    "viral": 1,
    "ls_tcr_on_viral_pmhc": 2,
    "viral_tcr_on_ls_pmhc": 3,
    "ls_tcr_on_decoy_viral_pmhc": 4,
    "viral_tcr_on_decoy_ls_pmhc": 5,
}

STRUCTURE_SEQUENCE_REQUIREMENT_COLUMNS = (
    "requirement_id",
    "sequence_target_id",
    "model_id",
    "candidate_id",
    "target_context",
    "candidate_tier",
    "triage_score",
    "target_label",
    "sequence_role",
    "sequence_name",
    "cdr3",
    "v_gene",
    "j_gene",
    "hla",
    "sequence",
    "has_lookup_fields",
    "missing_lookup_fields",
)

STRUCTURE_SEQUENCE_TARGET_COLUMNS = (
    "sequence_target_id",
    "sequence_role",
    "sequence_name",
    "cdr3",
    "v_gene",
    "j_gene",
    "hla",
    "sequence",
    "has_lookup_fields",
    "missing_lookup_fields",
    "model_count",
    "candidate_count",
    "max_triage_score",
    "target_contexts",
)

STRUCTURE_SEQUENCE_TARGET_SUMMARY_COLUMNS = (
    "sequence_role",
    "sequence_target_count",
    "requirement_count",
    "fillable_target_count",
    "blocked_target_count",
    "filled_sequence_count",
    "unfilled_sequence_count",
    "top_model_count",
    "max_triage_score",
)

STRUCTURE_SEQUENCE_FILL_TEMPLATE_COLUMNS = (
    "sequence_target_id",
    "sequence_role",
    "sequence_name",
    "fill_status",
    "missing_lookup_fields",
    "model_count",
    "candidate_count",
    "max_triage_score",
    "target_contexts",
    "cdr3",
    "v_gene",
    "j_gene",
    "hla",
    "sequence",
    "sequence_source",
    "sequence_accession",
    "sequence_url",
    "curator_notes",
)

STRUCTURE_SEQUENCE_SOURCE_COLUMNS = (
    "sequence_role",
    "sequence_name",
    "cdr3",
    "v_gene",
    "j_gene",
    "hla",
    "sequence",
    "sequence_source",
    "sequence_accession",
    "sequence_url",
    "curator_notes",
)

TCR_GERMLINE_TARGET_COLUMNS = (
    "segment_target_id",
    "chain",
    "segment_role",
    "gene",
    "sequence",
    "sequence_source",
    "sequence_accession",
    "sequence_url",
    "curator_notes",
    "target_count",
    "model_count",
    "candidate_count",
    "max_triage_score",
)

TCR_GERMLINE_SOURCE_COLUMNS = (
    "chain",
    "segment_role",
    "gene",
    "allele",
    "sequence",
    "sequence_source",
    "sequence_accession",
    "sequence_url",
    "curator_notes",
)

SEQUENCE_ROLE_ORDER = {
    "tcr_alpha_variable": 0,
    "tcr_beta_variable": 1,
    "hla_class_i_heavy_chain": 2,
    "beta_2_microglobulin": 3,
}

TCR_GERMLINE_SEGMENT_ORDER = {
    "trav": 0,
    "traj": 1,
    "trbv": 2,
    "trbj": 3,
}

TCR_SEQUENCE_ROLES = frozenset({"tcr_alpha_variable", "tcr_beta_variable"})

MODEL_INPUT_SEQUENCE_COLUMNS = (
    ("tcr_alpha_variable", "tcr_alpha_variable_sequence", "TCR alpha variable domain"),
    ("tcr_beta_variable", "tcr_beta_variable_sequence", "TCR beta variable domain"),
    ("hla_class_i_heavy_chain", "hla_sequence", "HLA class I heavy chain"),
    ("beta_2_microglobulin", "b2m_sequence", "beta-2-microglobulin"),
)

MODEL_INPUT_CHAIN_COLUMNS = (
    ("A", "hla_sequence", "hla_class_i_heavy_chain"),
    ("B", "b2m_sequence", "beta_2_microglobulin"),
    ("C", "peptide", "peptide"),
    ("D", "tcr_alpha_variable_sequence", "tcr_alpha_variable"),
    ("E", "tcr_beta_variable_sequence", "tcr_beta_variable"),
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


def build_structure_model_plan(candidate_shortlist: pd.DataFrame) -> pd.DataFrame:
    """Explode each candidate into planned LS-side and viral-side TCR-pMHC rows."""
    if candidate_shortlist.empty:
        return pd.DataFrame(columns=STRUCTURE_MODEL_PLAN_COLUMNS)

    rows = []
    for row in candidate_shortlist.to_dict("records"):
        rows.append(_structure_model_row(row, target_context="ls"))
        rows.append(_structure_model_row(row, target_context="viral"))

    return (
        pd.DataFrame(rows, columns=STRUCTURE_MODEL_PLAN_COLUMNS)
        .sort_values(
            ["triage_score", "candidate_id", "target_context"],
            ascending=[False, True, True],
        )
        .reset_index(drop=True)
    )


def build_structure_sequence_requirements(
    model_plan: pd.DataFrame,
) -> pd.DataFrame:
    """Build per-model missing sequence requirements for TCR-pMHC modeling."""
    if model_plan.empty:
        return pd.DataFrame(columns=STRUCTURE_SEQUENCE_REQUIREMENT_COLUMNS)

    rows = []
    for row in model_plan.to_dict("records"):
        rows.extend(_sequence_requirement_rows(row))

    return (
        pd.DataFrame(rows, columns=STRUCTURE_SEQUENCE_REQUIREMENT_COLUMNS)
        .assign(_role_order=lambda df: df["sequence_role"].map(SEQUENCE_ROLE_ORDER))
        .sort_values(
            ["triage_score", "model_id", "_role_order"],
            ascending=[False, True, True],
        )
        .drop(columns="_role_order")
        .reset_index(drop=True)
    )


def build_structure_sequence_targets(
    sequence_requirements: pd.DataFrame,
) -> pd.DataFrame:
    """Deduplicate per-model sequence requirements into fillable targets."""
    if sequence_requirements.empty:
        return pd.DataFrame(columns=STRUCTURE_SEQUENCE_TARGET_COLUMNS)

    keyed = sequence_requirements.assign(
        _sequence_target_key=lambda df: [
            _sequence_target_key(row) for row in df.to_dict("records")
        ]
    )
    rows = [
        _sequence_target_row(group.reset_index(drop=True))
        for _, group in keyed.groupby("_sequence_target_key", sort=False)
    ]

    return (
        pd.DataFrame(rows, columns=STRUCTURE_SEQUENCE_TARGET_COLUMNS)
        .assign(_role_order=lambda df: df["sequence_role"].map(SEQUENCE_ROLE_ORDER))
        .sort_values(
            ["max_triage_score", "model_count", "_role_order", "sequence_name"],
            ascending=[False, False, True, True],
        )
        .drop(columns="_role_order")
        .reset_index(drop=True)
    )


def build_structure_sequence_target_summary(
    sequence_targets: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize structure sequence targets by sequence role."""
    if sequence_targets.empty:
        return pd.DataFrame(columns=STRUCTURE_SEQUENCE_TARGET_SUMMARY_COLUMNS)

    summary = (
        sequence_targets.assign(
            _has_lookup_fields=lambda df: [
                _target_has_lookup_fields(row) for row in df.to_dict("records")
            ],
            _has_sequence=lambda df: df["sequence"].map(_text).ne(""),
        )
        .groupby("sequence_role", dropna=False)
        .agg(
            sequence_target_count=("sequence_target_id", "size"),
            requirement_count=("model_count", "sum"),
            fillable_target_count=("_has_lookup_fields", "sum"),
            filled_sequence_count=("_has_sequence", "sum"),
            top_model_count=("model_count", "max"),
            max_triage_score=("max_triage_score", "max"),
        )
        .reset_index()
        .assign(
            blocked_target_count=lambda df: (
                df["sequence_target_count"] - df["fillable_target_count"]
            ),
            unfilled_sequence_count=lambda df: (
                df["sequence_target_count"] - df["filled_sequence_count"]
            ),
            _role_order=lambda df: df["sequence_role"].map(SEQUENCE_ROLE_ORDER),
        )
        .sort_values("_role_order")
        .reset_index(drop=True)
    )

    return summary.loc[:, STRUCTURE_SEQUENCE_TARGET_SUMMARY_COLUMNS]


def build_structure_sequence_fill_template(
    sequence_targets: pd.DataFrame,
    sequence_sources: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Build a fillable sequence-curation template from unique targets."""
    if sequence_targets.empty:
        return pd.DataFrame(columns=STRUCTURE_SEQUENCE_FILL_TEMPLATE_COLUMNS)

    source_by_target = _sequence_sources_by_target_id(sequence_sources)
    rows = [
        _sequence_fill_template_row(
            row,
            source_by_target.get(row["sequence_target_id"]),
        )
        for row in sequence_targets.to_dict("records")
    ]

    return (
        pd.DataFrame(rows, columns=STRUCTURE_SEQUENCE_FILL_TEMPLATE_COLUMNS)
        .assign(
            _fill_status_order=lambda df: df["fill_status"].map(
                {
                    "needs_sequence": 0,
                    "filled": 1,
                    "blocked_lookup_fields": 2,
                }
            ),
            _role_order=lambda df: df["sequence_role"].map(SEQUENCE_ROLE_ORDER),
        )
        .sort_values(
            [
                "_fill_status_order",
                "max_triage_score",
                "model_count",
                "_role_order",
                "sequence_name",
            ],
            ascending=[True, False, False, True, True],
        )
        .drop(columns=["_fill_status_order", "_role_order"])
        .reset_index(drop=True)
    )


def build_tcr_germline_targets(
    sequence_targets: pd.DataFrame,
    sequence_requirements: pd.DataFrame,
    germline_sources: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Deduplicate missing TCR variable-domain targets into V/J genes."""
    if sequence_targets.empty:
        return pd.DataFrame(columns=TCR_GERMLINE_TARGET_COLUMNS)

    tcr_targets = _fillable_tcr_targets(sequence_targets)
    if tcr_targets.empty:
        return pd.DataFrame(columns=TCR_GERMLINE_TARGET_COLUMNS)

    rows = _tcr_germline_rows(tcr_targets, sequence_requirements)
    if not rows:
        return pd.DataFrame(columns=TCR_GERMLINE_TARGET_COLUMNS)

    source_by_segment = _tcr_germline_sources_by_segment_id(germline_sources)
    grouped = (
        pd.DataFrame(rows)
        .groupby(["chain", "segment_role", "gene"], sort=False)
        .agg(
            sequence_target_ids=("sequence_target_id", _join_unique),
            model_count=("model_id", "nunique"),
            candidate_count=("candidate_id", "nunique"),
            max_triage_score=("triage_score", "max"),
        )
        .reset_index()
        .assign(target_count=lambda df: df["sequence_target_ids"].str.count(";") + 1)
    )
    target_rows = [
        _tcr_germline_output_row(row, source_by_segment)
        for row in grouped.to_dict("records")
    ]

    return (
        pd.DataFrame(target_rows, columns=TCR_GERMLINE_TARGET_COLUMNS)
        .assign(
            _segment_order=lambda df: df["segment_role"].map(
                TCR_GERMLINE_SEGMENT_ORDER
            ),
        )
        .sort_values(
            [
                "max_triage_score",
                "target_count",
                "_segment_order",
                "gene",
            ],
            ascending=[False, False, True, True],
        )
        .loc[:, TCR_GERMLINE_TARGET_COLUMNS]
        .reset_index(drop=True)
    )


def build_tcr_variable_sequence_sources(
    sequence_targets: pd.DataFrame,
    germline_sources: pd.DataFrame,
) -> pd.DataFrame:
    """Assemble full TCR variable domains from germline V/J and observed CDR3."""
    if sequence_targets.empty:
        return pd.DataFrame(columns=STRUCTURE_SEQUENCE_SOURCE_COLUMNS)

    source_by_segment = _tcr_germline_sources_by_segment_id(germline_sources)
    rows = []
    for target in _fillable_tcr_targets(sequence_targets).to_dict("records"):
        v_segment_role, j_segment_role = _tcr_segment_roles(target["sequence_role"])
        v_source = _tcr_germline_segment_source(
            source_by_segment,
            segment_role=v_segment_role,
            gene=_text(target["v_gene"]),
        )
        j_source = _tcr_germline_segment_source(
            source_by_segment,
            segment_role=j_segment_role,
            gene=_text(target["j_gene"]),
        )
        rows.append(
            _tcr_variable_sequence_source_row(
                target=target,
                v_source=v_source,
                j_source=j_source,
            )
        )

    return (
        pd.DataFrame(rows, columns=STRUCTURE_SEQUENCE_SOURCE_COLUMNS)
        .assign(_role_order=lambda df: df["sequence_role"].map(SEQUENCE_ROLE_ORDER))
        .sort_values(
            ["_role_order", "sequence_name"],
            ascending=[True, True],
        )
        .drop(columns="_role_order")
        .reset_index(drop=True)
    )


def build_structure_model_inputs(
    model_plan: pd.DataFrame,
    sequence_requirements: pd.DataFrame,
    sequence_fill_template: pd.DataFrame,
) -> pd.DataFrame:
    """Build per-model sequence manifests for ready TCR-pMHC inputs."""
    if model_plan.empty:
        return pd.DataFrame(columns=STRUCTURE_MODEL_INPUT_COLUMNS)

    requirements_by_model = _sequence_requirements_by_model(sequence_requirements)
    sequence_by_target = _filled_sequences_by_target_id(sequence_fill_template)
    rows = [
        _structure_model_input_row(
            row,
            requirements_by_model.get(_text(row["model_id"]), {}),
            sequence_by_target,
        )
        for row in model_plan.to_dict("records")
    ]

    return pd.DataFrame(rows, columns=STRUCTURE_MODEL_INPUT_COLUMNS)


def build_boltz_structure_batch(
    top_ready_model_inputs: pd.DataFrame,
    structure_model_inputs: pd.DataFrame,
) -> pd.DataFrame:
    """Select full sequence rows for the top Boltz structure batch."""
    if top_ready_model_inputs.empty or structure_model_inputs.empty:
        return pd.DataFrame(columns=BOLTZ_STRUCTURE_BATCH_COLUMNS)

    batch_keys = top_ready_model_inputs.loc[
        :,
        ["model_input_id", "selection_rank", "batch_name"],
    ]
    batch = structure_model_inputs.merge(
        batch_keys,
        on="model_input_id",
        how="inner",
    )
    if batch.empty:
        return pd.DataFrame(columns=BOLTZ_STRUCTURE_BATCH_COLUMNS)

    return (
        batch.assign(
            triage_score=lambda df: pd.to_numeric(df["triage_score"]),
            boltz_run_name=lambda df: df["batch_name"] + "__" + df["model_input_id"],
            boltz_json=lambda df: "boltz/" + df["model_input_id"] + ".json",
            _context_order=lambda df: df["target_context"].map(MODEL_CONTEXT_ORDER),
        )
        .sort_values(["selection_rank", "_context_order"])
        .loc[:, BOLTZ_STRUCTURE_BATCH_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_priority_boltz_batch(
    priority_queue: pd.DataFrame,
    ready_model_inputs: pd.DataFrame,
    structure_model_inputs: pd.DataFrame,
    max_non_cmv: int = 1,
    max_public_cmv: int = 2,
    batch_name: str = "deng_priority_boltz",
    boltz_json_dir: str = "boltz_deng_priority",
) -> pd.DataFrame:
    """Build native Boltz rows for the top Deng-supported unmodeled pairs."""
    if max_non_cmv < 0:
        raise ValueError("max_non_cmv must be non-negative.")
    if max_public_cmv < 0:
        raise ValueError("max_public_cmv must be non-negative.")
    if priority_queue.empty or ready_model_inputs.empty or structure_model_inputs.empty:
        return pd.DataFrame(columns=DENG_PRIORITY_BOLTZ_BATCH_COLUMNS)

    selected_pairs = _select_deng_priority_pairs(
        priority_queue,
        max_non_cmv=max_non_cmv,
        max_public_cmv=max_public_cmv,
    )
    if selected_pairs.empty:
        return pd.DataFrame(columns=DENG_PRIORITY_BOLTZ_BATCH_COLUMNS)

    ready_inputs = _select_deng_priority_ready_model_inputs(
        selected_pairs,
        ready_model_inputs,
        batch_name,
    )
    if ready_inputs.empty:
        return pd.DataFrame(columns=DENG_PRIORITY_BOLTZ_BATCH_COLUMNS)

    batch = build_boltz_structure_batch(ready_inputs, structure_model_inputs)
    if batch.empty:
        return pd.DataFrame(columns=DENG_PRIORITY_BOLTZ_BATCH_COLUMNS)

    priority_columns = (
        "candidate_id",
        "structure_priority_rank",
        "priority_tier",
        "structure_priority_score",
        "priority_reason",
        "sample_count",
        "hla_compatible_match_rows",
        "beta_group_id",
    )
    return (
        batch.assign(
            boltz_json=lambda df: (
                boltz_json_dir.rstrip("/") + "/" + df["model_input_id"] + ".json"
            )
        )
        .merge(
            selected_pairs.loc[:, priority_columns],
            on="candidate_id",
            how="left",
            validate="many_to_one",
        )
        .loc[:, DENG_PRIORITY_BOLTZ_BATCH_COLUMNS]
        .reset_index(drop=True)
    )


def build_boltz_cross_dock_batch(
    native_batch: pd.DataFrame,
    structure_model_inputs: pd.DataFrame,
    batch_name: str = "first_boltz_cross_dock",
    boltz_json_dir: str = "boltz_cross_dock",
) -> pd.DataFrame:
    """Build swapped TCR-on-opposite-pMHC Boltz rows from native LS/viral pairs."""
    if native_batch.empty or structure_model_inputs.empty:
        return pd.DataFrame(columns=BOLTZ_CROSS_DOCK_BATCH_COLUMNS)

    model_inputs_by_id = {
        _text(row["model_input_id"]): row
        for row in structure_model_inputs.to_dict("records")
    }
    rows = []
    for _, group in native_batch.groupby("candidate_id", sort=False):
        native_by_context = {
            _text(row["target_context"]): row
            for row in group.to_dict("records")
            if _text(row["target_context"]) in {"ls", "viral"}
        }
        if set(native_by_context) != {"ls", "viral"}:
            continue

        ls_run = native_by_context["ls"]
        viral_run = native_by_context["viral"]
        ls_model = model_inputs_by_id[_text(ls_run["model_input_id"])]
        viral_model = model_inputs_by_id[_text(viral_run["model_input_id"])]
        rows.extend(
            [
                _boltz_cross_dock_row(
                    native_run=ls_run,
                    source_tcr=ls_model,
                    target_pmhc=viral_model,
                    source_tcr_context="ls",
                    target_pmhc_context="viral",
                    batch_name=batch_name,
                    boltz_json_dir=boltz_json_dir,
                ),
                _boltz_cross_dock_row(
                    native_run=viral_run,
                    source_tcr=viral_model,
                    target_pmhc=ls_model,
                    source_tcr_context="viral",
                    target_pmhc_context="ls",
                    batch_name=batch_name,
                    boltz_json_dir=boltz_json_dir,
                ),
            ]
        )

    if not rows:
        return pd.DataFrame(columns=BOLTZ_CROSS_DOCK_BATCH_COLUMNS)

    return (
        pd.DataFrame(rows, columns=BOLTZ_CROSS_DOCK_BATCH_COLUMNS)
        .assign(_context_order=lambda df: df["target_context"].map(MODEL_CONTEXT_ORDER))
        .sort_values(["selection_rank", "_context_order"])
        .drop(columns="_context_order")
        .reset_index(drop=True)
    )


def build_boltz_decoy_batch(
    ready_model_pairs: pd.DataFrame,
    structure_model_inputs: pd.DataFrame,
    max_decoys_per_source: int = 2,
    max_peptide_length_delta: int = 1,
    batch_name: str = "matched_boltz_decoy",
    boltz_json_dir: str = "boltz_decoys",
) -> pd.DataFrame:
    """Build same-HLA wrong-pMHC Boltz rows for ready LS/viral TCR pairs."""
    if max_decoys_per_source <= 0:
        raise ValueError("max_decoys_per_source must be positive.")
    if max_peptide_length_delta < 0:
        raise ValueError("max_peptide_length_delta must be non-negative.")
    if ready_model_pairs.empty or structure_model_inputs.empty:
        return pd.DataFrame(columns=BOLTZ_DECOY_BATCH_COLUMNS)

    models_by_id = {
        _text(row["model_input_id"]): row
        for row in structure_model_inputs.to_dict("records")
        if _text(row.get("model_input_status")) == "ready"
    }
    target_pmhcs = _unique_ready_pmhcs(structure_model_inputs)
    rows = []
    for pair in ready_model_pairs.to_dict("records"):
        for source_context, target_context in (("ls", "viral"), ("viral", "ls")):
            source_key = _text(pair[f"{source_context}_model_input_id"])
            target_key = _text(pair[f"{target_context}_model_input_id"])
            source_tcr = models_by_id.get(source_key)
            true_target = models_by_id.get(target_key)
            if source_tcr is None or true_target is None:
                continue

            decoy_targets = _select_decoy_pmhcs(
                target_pmhcs,
                source_pair=pair,
                true_target=true_target,
                target_context=target_context,
                max_decoys=max_decoys_per_source,
                max_peptide_length_delta=max_peptide_length_delta,
            )
            rows.extend(
                _boltz_decoy_row(
                    source_pair=pair,
                    source_tcr=source_tcr,
                    target_pmhc=target_pmhc,
                    source_tcr_context=source_context,
                    target_pmhc_context=target_context,
                    decoy_rank=decoy_rank,
                    batch_name=batch_name,
                    boltz_json_dir=boltz_json_dir,
                )
                for decoy_rank, target_pmhc in enumerate(
                    decoy_targets.to_dict("records"),
                    start=1,
                )
            )

    if not rows:
        return pd.DataFrame(columns=BOLTZ_DECOY_BATCH_COLUMNS)

    return (
        pd.DataFrame(rows, columns=BOLTZ_DECOY_BATCH_COLUMNS)
        .assign(_context_order=lambda df: df["target_context"].map(MODEL_CONTEXT_ORDER))
        .sort_values(["selection_rank", "_context_order", "decoy_rank"])
        .drop(columns="_context_order")
        .reset_index(drop=True)
    )


def build_boltz_decoy_submit_batch(
    decoy_batch: pd.DataFrame,
    max_rows: int | None = 25,
) -> pd.DataFrame:
    """Prioritize matched wrong-pMHC decoys for the first Boltz null run."""
    if max_rows is not None and max_rows <= 0:
        raise ValueError("max_rows must be positive or None.")
    if decoy_batch.empty:
        return pd.DataFrame(columns=BOLTZ_DECOY_SUBMIT_BATCH_COLUMNS)

    submit_batch = (
        decoy_batch.assign(
            _selection_rank=lambda df: pd.to_numeric(df["selection_rank"]),
            _decoy_rank=lambda df: pd.to_numeric(df["decoy_rank"]),
            _context_order=lambda df: df["target_context"].map(MODEL_CONTEXT_ORDER),
        )
        .sort_values(
            ["_decoy_rank", "_selection_rank", "_context_order", "model_input_id"],
        )
        .drop(columns=["_selection_rank", "_decoy_rank", "_context_order"])
        .reset_index(drop=True)
    )
    if max_rows is not None:
        submit_batch = submit_batch.head(max_rows).reset_index(drop=True)

    return submit_batch.assign(
        submit_rank=range(1, len(submit_batch) + 1),
    ).loc[:, list(BOLTZ_DECOY_SUBMIT_BATCH_COLUMNS)]


def build_deng_priority_boltz_decoy_pairs(
    deng_priority_batch: pd.DataFrame,
) -> pd.DataFrame:
    """Collapse native Deng Boltz rows to paired LS/viral inputs for decoys."""
    if deng_priority_batch.empty:
        return pd.DataFrame(columns=DENG_PRIORITY_BOLTZ_DECOY_PAIR_COLUMNS)

    native_batch = deng_priority_batch.loc[
        deng_priority_batch["target_context"].isin(["ls", "viral"])
    ]
    rows = []
    for _, group in native_batch.groupby("candidate_id", sort=False):
        by_context = {
            _text(row["target_context"]): row for row in group.to_dict("records")
        }
        if set(by_context) != {"ls", "viral"}:
            continue

        ls_row = by_context["ls"]
        viral_row = by_context["viral"]
        rows.append(
            {
                "selection_rank": int(ls_row["selection_rank"]),
                "candidate_id": ls_row["candidate_id"],
                "candidate_tier": ls_row["candidate_tier"],
                "triage_score": int(ls_row["triage_score"]),
                "ls_clone_id": ls_row["ls_clone_id"],
                "ls_epitope": ls_row["ls_epitope"],
                "viral_antigen_species": ls_row["viral_antigen_species"],
                "ls_model_input_id": ls_row["model_input_id"],
                "viral_model_input_id": viral_row["model_input_id"],
            }
        )

    if not rows:
        return pd.DataFrame(columns=DENG_PRIORITY_BOLTZ_DECOY_PAIR_COLUMNS)

    return (
        pd.DataFrame(rows, columns=DENG_PRIORITY_BOLTZ_DECOY_PAIR_COLUMNS)
        .sort_values(["selection_rank", "candidate_id"])
        .reset_index(drop=True)
    )


def _select_deng_priority_pairs(
    priority_queue: pd.DataFrame,
    max_non_cmv: int,
    max_public_cmv: int,
) -> pd.DataFrame:
    ready = priority_queue.loc[priority_queue["ready_for_new_boltz"].map(_bool)].copy()
    if ready.empty:
        return ready

    ready["structure_priority_rank"] = pd.to_numeric(
        ready["structure_priority_rank"],
        errors="coerce",
    )
    ready = ready.sort_values(["structure_priority_rank", "candidate_id"])
    non_cmv = ready.loc[ready["priority_tier"].eq("ready_non_cmv")].head(max_non_cmv)
    public_cmv = ready.loc[ready["priority_tier"].eq("ready_public_cmv")].head(
        max_public_cmv
    )
    selected = pd.concat([non_cmv, public_cmv], ignore_index=True)
    if selected.empty:
        return selected

    return selected.sort_values(
        ["structure_priority_rank", "candidate_id"]
    ).reset_index(drop=True)


def _select_deng_priority_ready_model_inputs(
    selected_pairs: pd.DataFrame,
    ready_model_inputs: pd.DataFrame,
    batch_name: str,
) -> pd.DataFrame:
    selected = selected_pairs.loc[:, ["candidate_id"]].assign(
        selection_rank=lambda df: range(1, len(df) + 1),
        batch_name=batch_name,
    )
    model_inputs = ready_model_inputs.merge(
        selected,
        on="candidate_id",
        how="inner",
        validate="many_to_one",
    )
    complete_candidates = set(
        model_inputs.groupby("candidate_id")["target_context"]
        .agg(lambda values: {"ls", "viral"}.issubset(set(values)))
        .loc[lambda values: values]
        .index
    )
    model_inputs = model_inputs.loc[
        model_inputs["candidate_id"].isin(complete_candidates)
        & model_inputs["target_context"].isin(["ls", "viral"])
    ]

    return model_inputs.loc[:, ["model_input_id", "selection_rank", "batch_name"]]


def build_boltz_run_summary(
    batch: pd.DataFrame,
    experiments_dir: Path,
) -> pd.DataFrame:
    """Summarize downloaded Boltz runs for a structure batch."""
    if batch.empty:
        return pd.DataFrame(columns=BOLTZ_RUN_SUMMARY_COLUMNS)

    return (
        pd.DataFrame(
            [
                _boltz_run_summary_row(row, Path(experiments_dir))
                for row in batch.to_dict("records")
            ],
            columns=BOLTZ_RUN_SUMMARY_COLUMNS,
        )
        .assign(_context_order=lambda df: df["target_context"].map(MODEL_CONTEXT_ORDER))
        .sort_values(["selection_rank", "_context_order"])
        .drop(columns="_context_order")
        .reset_index(drop=True)
    )


def build_deng_priority_boltz_run_summary(
    deng_priority_batch: pd.DataFrame,
    experiments_dir: Path,
) -> pd.DataFrame:
    """Summarize Deng-prioritized Boltz runs with cohort support metadata."""
    if deng_priority_batch.empty:
        return pd.DataFrame(columns=DENG_PRIORITY_BOLTZ_RUN_SUMMARY_COLUMNS)

    rows = []
    for row in deng_priority_batch.to_dict("records"):
        rows.append(
            {
                **{
                    column: row[column]
                    for column in DENG_PRIORITY_BOLTZ_RUN_SUMMARY_PREFIX_COLUMNS
                },
                **_boltz_run_summary_row(row, Path(experiments_dir)),
            }
        )

    return (
        pd.DataFrame(rows, columns=DENG_PRIORITY_BOLTZ_RUN_SUMMARY_COLUMNS)
        .assign(
            _selection_rank=lambda df: pd.to_numeric(df["selection_rank"]),
            _context_order=lambda df: df["target_context"].map(MODEL_CONTEXT_ORDER),
        )
        .sort_values(["_selection_rank", "_context_order"])
        .drop(columns=["_selection_rank", "_context_order"])
        .reset_index(drop=True)
    )


def build_boltz_decoy_run_summary(
    decoy_submit_batch: pd.DataFrame,
    experiments_dir: Path,
) -> pd.DataFrame:
    """Summarize downloaded Boltz runs with matched wrong-pMHC metadata."""
    if decoy_submit_batch.empty:
        return pd.DataFrame(columns=BOLTZ_DECOY_RUN_SUMMARY_COLUMNS)

    rows = []
    for row in decoy_submit_batch.to_dict("records"):
        rows.append(
            {
                **{
                    column: row[column]
                    for column in BOLTZ_DECOY_RUN_SUMMARY_PREFIX_COLUMNS
                },
                **_boltz_run_summary_row(row, Path(experiments_dir)),
            }
        )

    return (
        pd.DataFrame(rows, columns=BOLTZ_DECOY_RUN_SUMMARY_COLUMNS)
        .sort_values("submit_rank")
        .reset_index(drop=True)
    )


def alphafold3_model_input(row: pd.Series | dict[str, object]) -> dict[str, object]:
    """Build an AlphaFold 3 JSON payload from a ready model input row."""
    return {
        "name": _text(row["model_input_id"]),
        "modelSeeds": [1],
        "sequences": [
            {
                "protein": {
                    "id": chain_id,
                    "sequence": sequence,
                }
            }
            for chain_id, sequence, _ in _model_input_chain_sequences(row)
        ],
        "dialect": "alphafold3",
        "version": 1,
    }


def boltz_structure_payload(row: pd.Series | dict[str, object]) -> dict[str, object]:
    """Build a Boltz structure-and-binding API payload for a model input row."""
    return {
        "entities": [
            {
                "type": "protein",
                "chain_ids": [chain_id],
                "value": sequence,
            }
            for chain_id, sequence, _ in _model_input_chain_sequences(row)
        ],
    }


def _boltz_run_summary_row(
    row: dict[str, object],
    experiments_dir: Path,
) -> dict[str, object]:
    run_dir = experiments_dir / _text(row["boltz_run_name"])
    run_json_path = run_dir / "run.json"
    prediction_dir = run_dir / "outputs" / "files" / "prediction"
    metrics_json_path = prediction_dir / "metrics.json"
    predicted_cif = _first_file(prediction_dir, "*_predicted.cif")
    pae_npz = _first_file(prediction_dir, "*_pae.npz")
    run = _read_json(run_json_path)
    metrics = _read_json(metrics_json_path).get("best_sample", {}).get("metrics", {})

    return {
        "selection_rank": int(row["selection_rank"]),
        "batch_name": row["batch_name"],
        "model_input_id": row["model_input_id"],
        "model_id": row["model_id"],
        "candidate_id": row["candidate_id"],
        "target_context": row["target_context"],
        "candidate_tier": row["candidate_tier"],
        "triage_score": int(row["triage_score"]),
        "ls_clone_id": row["ls_clone_id"],
        "ls_epitope": row["ls_epitope"],
        "viral_antigen_species": row["viral_antigen_species"],
        "target_label": row["target_label"],
        "peptide": row["peptide"],
        "hla": row["hla"],
        "boltz_run_name": row["boltz_run_name"],
        "download_status": _boltz_download_status(
            run_dir=run_dir,
            run_json_path=run_json_path,
            metrics_json_path=metrics_json_path,
            predicted_cif=predicted_cif,
            pae_npz=pae_npz,
        ),
        "boltz_status": _text(run.get("status", "")),
        "job_id": _text(run.get("id", "")),
        "model": _text(run.get("model", "")),
        "version": _text(run.get("version", "")),
        "workspace_id": _text(run.get("workspace_id", "")),
        "created_at": _text(run.get("created_at", "")),
        "started_at": _text(run.get("started_at", "")),
        "completed_at": _text(run.get("completed_at", "")),
        "expires_at": _text(run.get("expires_at", "")),
        "error": _boltz_error(run.get("error")),
        **{column: metrics.get(column) for column in BOLTZ_METRIC_COLUMNS},
        "run_dir": run_dir.as_posix(),
        "run_json": _existing_path(run_json_path),
        "metrics_json": _existing_path(metrics_json_path),
        "predicted_cif": "" if predicted_cif is None else predicted_cif.as_posix(),
        "pae_npz": "" if pae_npz is None else pae_npz.as_posix(),
    }


def _boltz_cross_dock_row(
    native_run: dict[str, object],
    source_tcr: dict[str, object],
    target_pmhc: dict[str, object],
    source_tcr_context: str,
    target_pmhc_context: str,
    batch_name: str,
    boltz_json_dir: str,
) -> dict[str, object]:
    target_context = f"{source_tcr_context}_tcr_on_{target_pmhc_context}_pmhc"
    model_input_id = f"{_text(native_run['candidate_id']).replace(':', '_')}_{target_context}"
    source_label = _cross_dock_context_label(source_tcr_context, native_run)
    target_label = _cross_dock_context_label(target_pmhc_context, native_run)

    return {
        "selection_rank": int(native_run["selection_rank"]),
        "batch_name": batch_name,
        "model_input_id": model_input_id,
        "model_id": f"{native_run['candidate_id']}:{target_context}",
        "candidate_id": native_run["candidate_id"],
        "target_context": target_context,
        "source_tcr_context": source_tcr_context,
        "target_pmhc_context": target_pmhc_context,
        "source_tcr_model_input_id": source_tcr["model_input_id"],
        "target_pmhc_model_input_id": target_pmhc["model_input_id"],
        "candidate_tier": native_run["candidate_tier"],
        "triage_score": int(native_run["triage_score"]),
        "ls_clone_id": native_run["ls_clone_id"],
        "ls_epitope": native_run["ls_epitope"],
        "viral_antigen_species": native_run["viral_antigen_species"],
        "source_tcr_label": source_label,
        "target_label": f"{source_label} TCR on {target_label} pMHC",
        "peptide": target_pmhc["peptide"],
        "hla": target_pmhc["hla"],
        "cdr3a": source_tcr["cdr3a"],
        "trav": source_tcr["trav"],
        "traj": source_tcr["traj"],
        "cdr3b": source_tcr["cdr3b"],
        "trbv": source_tcr["trbv"],
        "trbj": source_tcr["trbj"],
        "tcr_alpha_variable_sequence": source_tcr["tcr_alpha_variable_sequence"],
        "tcr_beta_variable_sequence": source_tcr["tcr_beta_variable_sequence"],
        "hla_sequence": target_pmhc["hla_sequence"],
        "b2m_sequence": target_pmhc["b2m_sequence"],
        "boltz_run_name": f"{batch_name}__{model_input_id}",
        "boltz_json": f"{boltz_json_dir.rstrip('/')}/{model_input_id}.json",
    }


def _cross_dock_context_label(
    context: str,
    row: dict[str, object],
) -> object:
    if context == "ls":
        return row["ls_epitope"]
    if context == "viral":
        return row["viral_antigen_species"]

    raise ValueError(f"Unknown cross-dock context: {context}")


def _unique_ready_pmhcs(structure_model_inputs: pd.DataFrame) -> pd.DataFrame:
    if structure_model_inputs.empty:
        return pd.DataFrame(columns=STRUCTURE_MODEL_INPUT_COLUMNS)

    return (
        structure_model_inputs.loc[
            structure_model_inputs["model_input_status"].eq("ready")
            & structure_model_inputs["target_context"].isin(["ls", "viral"])
        ]
        .sort_values(
            ["triage_score", "candidate_id"],
            ascending=[False, True],
        )
        .drop_duplicates(["target_context", "hla", "peptide", "target_label"])
        .reset_index(drop=True)
    )


def _select_decoy_pmhcs(
    target_pmhcs: pd.DataFrame,
    source_pair: dict[str, object],
    true_target: dict[str, object],
    target_context: str,
    max_decoys: int,
    max_peptide_length_delta: int,
) -> pd.DataFrame:
    true_peptide = _text(true_target["peptide"])
    candidates = target_pmhcs.loc[
        target_pmhcs["target_context"].eq(target_context)
        & target_pmhcs["hla"].eq(true_target["hla"])
        & ~target_pmhcs["candidate_id"].eq(source_pair["candidate_id"])
        & ~target_pmhcs["peptide"].eq(true_peptide)
    ].copy()
    if candidates.empty:
        return candidates

    candidates["peptide_length_delta"] = candidates["peptide"].map(
        lambda peptide: abs(len(_text(peptide)) - len(true_peptide))
    )
    return (
        candidates.loc[
            candidates["peptide_length_delta"].le(max_peptide_length_delta)
        ]
        .assign(triage_score=lambda df: pd.to_numeric(df["triage_score"]))
        .sort_values(
            ["peptide_length_delta", "triage_score", "candidate_id"],
            ascending=[True, False, True],
        )
        .head(max_decoys)
        .reset_index(drop=True)
    )


def _boltz_decoy_row(
    source_pair: dict[str, object],
    source_tcr: dict[str, object],
    target_pmhc: dict[str, object],
    source_tcr_context: str,
    target_pmhc_context: str,
    decoy_rank: int,
    batch_name: str,
    boltz_json_dir: str,
) -> dict[str, object]:
    decoy_kind = f"{source_tcr_context}_tcr_on_decoy_{target_pmhc_context}_pmhc"
    decoy_id = _decoy_candidate_id(
        source_tcr["model_input_id"],
        target_pmhc["model_input_id"],
        decoy_kind,
    )
    model_input_id = _model_input_id(f"{decoy_id}:{decoy_kind}")

    source_label = _text(source_tcr["target_label"])
    target_pmhc_label = _text(target_pmhc["target_label"])
    return {
        "selection_rank": int(source_pair["selection_rank"]),
        "decoy_rank": decoy_rank,
        "batch_name": batch_name,
        "model_input_id": model_input_id,
        "model_id": f"{decoy_id}:{decoy_kind}",
        "candidate_id": decoy_id,
        "decoy_kind": decoy_kind,
        "source_candidate_id": source_pair["candidate_id"],
        "target_pmhc_candidate_id": target_pmhc["candidate_id"],
        "target_context": decoy_kind,
        "source_tcr_context": source_tcr_context,
        "target_pmhc_context": target_pmhc_context,
        "source_tcr_model_input_id": source_tcr["model_input_id"],
        "target_pmhc_model_input_id": target_pmhc["model_input_id"],
        "candidate_tier": source_pair["candidate_tier"],
        "triage_score": int(source_pair["triage_score"]),
        "source_candidate_tier": source_pair["candidate_tier"],
        "source_triage_score": int(source_pair["triage_score"]),
        "target_candidate_tier": target_pmhc["candidate_tier"],
        "target_triage_score": int(target_pmhc["triage_score"]),
        "ls_clone_id": source_pair["ls_clone_id"],
        "ls_epitope": source_pair["ls_epitope"],
        "viral_antigen_species": source_pair["viral_antigen_species"],
        "source_tcr_label": source_label,
        "target_pmhc_label": target_pmhc_label,
        "target_label": f"{source_label} TCR on decoy {target_pmhc_label} pMHC",
        "peptide": target_pmhc["peptide"],
        "hla": target_pmhc["hla"],
        "cdr3a": source_tcr["cdr3a"],
        "trav": source_tcr["trav"],
        "traj": source_tcr["traj"],
        "cdr3b": source_tcr["cdr3b"],
        "trbv": source_tcr["trbv"],
        "trbj": source_tcr["trbj"],
        "tcr_alpha_variable_sequence": source_tcr["tcr_alpha_variable_sequence"],
        "tcr_beta_variable_sequence": source_tcr["tcr_beta_variable_sequence"],
        "hla_sequence": target_pmhc["hla_sequence"],
        "b2m_sequence": target_pmhc["b2m_sequence"],
        "boltz_run_name": f"{batch_name}__{model_input_id}",
        "boltz_json": f"{boltz_json_dir.rstrip('/')}/{model_input_id}.json",
    }


def _decoy_candidate_id(
    source_model_input_id: object,
    target_model_input_id: object,
    decoy_kind: str,
) -> str:
    key = "|".join(
        [
            _text(source_model_input_id),
            _text(target_model_input_id),
            decoy_kind,
        ]
    )
    return f"ls_viral_decoy:{hashlib.sha1(key.encode()).hexdigest()[:12]}"


def multichain_fasta_model_input(row: pd.Series | dict[str, object]) -> str:
    """Build a compact multichain FASTA payload from a ready model input row."""
    return "\n".join(
        f">{chain_id}|protein|{label}\n{_wrap_sequence(sequence)}"
        for chain_id, sequence, label in _model_input_chain_sequences(row)
    ) + "\n"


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


def _structure_model_row(
    row: dict[str, object],
    target_context: str,
) -> dict[str, object]:
    if target_context == "ls":
        target_label = row["ls_epitope"]
        prefix = "ls"
        peptide_column = "ls_peptide"
        hla_column = "ls_hla"
    elif target_context == "viral":
        target_label = row["viral_antigen_species"]
        prefix = "viral"
        peptide_column = "viral_epitope"
        hla_column = "viral_hla"
    else:
        raise ValueError(f"Unknown target context: {target_context}")

    tcr_alpha_variable_sequence = _optional_text(
        row,
        f"{prefix}_tcr_alpha_variable_sequence",
    )
    tcr_beta_variable_sequence = _optional_text(
        row,
        f"{prefix}_tcr_beta_variable_sequence",
    )
    hla_sequence = _optional_text(row, f"{prefix}_hla_sequence")
    b2m_sequence = _optional_text(row, f"{prefix}_b2m_sequence")
    has_paired_cdr3 = _has_all(row, (f"{prefix}_cdr3a", f"{prefix}_cdr3b"))
    has_tcr_gene_calls = _has_all(
        row,
        (
            f"{prefix}_trav",
            f"{prefix}_traj",
            f"{prefix}_trbv",
            f"{prefix}_trbj",
        ),
    )
    has_pmhc_names = _has_all(row, (hla_column, peptide_column))
    has_full_tcr_sequences = _has_all_values(
        tcr_alpha_variable_sequence,
        tcr_beta_variable_sequence,
    )
    has_hla_sequence = _has_all_values(hla_sequence)
    has_b2m_sequence = _has_all_values(b2m_sequence)

    return {
        "model_id": f"{row['candidate_id']}:{target_context}",
        "candidate_id": row["candidate_id"],
        "target_context": target_context,
        "candidate_tier": row["candidate_tier"],
        "triage_score": int(row["triage_score"]),
        "ls_clone_id": row["ls_clone_id"],
        "ls_epitope": row["ls_epitope"],
        "viral_antigen_species": row["viral_antigen_species"],
        "viral_epitope": row["viral_epitope"],
        "same_hla": _bool(row["same_hla"]),
        "target_label": target_label,
        "peptide": row[peptide_column],
        "hla": row[hla_column],
        "cdr3a": row[f"{prefix}_cdr3a"],
        "trav": row[f"{prefix}_trav"],
        "traj": row[f"{prefix}_traj"],
        "cdr3b": row[f"{prefix}_cdr3b"],
        "trbv": row[f"{prefix}_trbv"],
        "trbj": row[f"{prefix}_trbj"],
        "tcr_alpha_variable_sequence": tcr_alpha_variable_sequence,
        "tcr_beta_variable_sequence": tcr_beta_variable_sequence,
        "hla_sequence": hla_sequence,
        "b2m_sequence": b2m_sequence,
        "has_paired_cdr3": has_paired_cdr3,
        "has_tcr_gene_calls": has_tcr_gene_calls,
        "has_pmhc_names": has_pmhc_names,
        "has_full_tcr_sequences": has_full_tcr_sequences,
        "has_hla_sequence": has_hla_sequence,
        "has_b2m_sequence": has_b2m_sequence,
        "tcr_pmhc_model_ready": (
            has_pmhc_names
            and has_full_tcr_sequences
            and has_hla_sequence
            and has_b2m_sequence
        ),
        "missing_inputs": _model_missing_inputs(
            target_context=target_context,
            has_paired_cdr3=has_paired_cdr3,
            has_tcr_gene_calls=has_tcr_gene_calls,
            has_pmhc_names=has_pmhc_names,
            has_full_tcr_sequences=has_full_tcr_sequences,
            has_hla_sequence=has_hla_sequence,
            has_b2m_sequence=has_b2m_sequence,
        ),
    }


def _sequence_target_row(group: pd.DataFrame) -> dict[str, object]:
    best = group.sort_values(
        ["triage_score", "requirement_id"],
        ascending=[False, True],
    ).iloc[0]
    cdr3 = _text(best["cdr3"])
    v_gene = _text(best["v_gene"])
    j_gene = _text(best["j_gene"])
    hla = _text(best["hla"])
    sequence = _first_text(group["sequence"])
    missing_lookup_fields = _text(best["missing_lookup_fields"])

    return {
        "sequence_target_id": _sequence_target_id(best),
        "sequence_role": best["sequence_role"],
        "sequence_name": _target_sequence_name(best),
        "cdr3": cdr3,
        "v_gene": v_gene,
        "j_gene": j_gene,
        "hla": hla,
        "sequence": sequence,
        "has_lookup_fields": not missing_lookup_fields,
        "missing_lookup_fields": missing_lookup_fields,
        "model_count": group["model_id"].nunique(),
        "candidate_count": group["candidate_id"].nunique(),
        "max_triage_score": int(pd.to_numeric(group["triage_score"]).max()),
        "target_contexts": _join_unique(group["target_context"]),
    }


def _sequence_requirement_rows(row: dict[str, object]) -> list[dict[str, object]]:
    return [
        _sequence_requirement_row(
            row,
            sequence_role="tcr_alpha_variable",
            sequence_name=f"{row['target_label']} TCR alpha variable domain",
            cdr3_column="cdr3a",
            v_gene_column="trav",
            j_gene_column="traj",
            sequence_column="tcr_alpha_variable_sequence",
        ),
        _sequence_requirement_row(
            row,
            sequence_role="tcr_beta_variable",
            sequence_name=f"{row['target_label']} TCR beta variable domain",
            cdr3_column="cdr3b",
            v_gene_column="trbv",
            j_gene_column="trbj",
            sequence_column="tcr_beta_variable_sequence",
        ),
        _sequence_requirement_row(
            row,
            sequence_role="hla_class_i_heavy_chain",
            sequence_name=row["hla"],
            hla_column="hla",
            sequence_column="hla_sequence",
        ),
        _sequence_requirement_row(
            row,
            sequence_role="beta_2_microglobulin",
            sequence_name="B2M",
            sequence_column="b2m_sequence",
        ),
    ]


def _sequence_fill_template_row(
    row: dict[str, object],
    source: dict[str, object] | None = None,
) -> dict[str, object]:
    source = source or {}
    sequence = _text(source.get("sequence", row["sequence"]))

    return {
        "sequence_target_id": row["sequence_target_id"],
        "sequence_role": row["sequence_role"],
        "sequence_name": row["sequence_name"],
        "fill_status": _sequence_fill_status(
            sequence=sequence,
            has_lookup_fields=_bool(row["has_lookup_fields"]),
        ),
        "missing_lookup_fields": row["missing_lookup_fields"],
        "model_count": row["model_count"],
        "candidate_count": row["candidate_count"],
        "max_triage_score": int(row["max_triage_score"]),
        "target_contexts": row["target_contexts"],
        "cdr3": row["cdr3"],
        "v_gene": row["v_gene"],
        "j_gene": row["j_gene"],
        "hla": row["hla"],
        "sequence": sequence,
        "sequence_source": source.get("sequence_source", ""),
        "sequence_accession": source.get("sequence_accession", ""),
        "sequence_url": source.get("sequence_url", ""),
        "curator_notes": source.get("curator_notes", ""),
    }


def _sequence_requirement_row(
    row: dict[str, object],
    sequence_role: str,
    sequence_name: object,
    sequence_column: str,
    cdr3_column: str | None = None,
    v_gene_column: str | None = None,
    j_gene_column: str | None = None,
    hla_column: str | None = None,
) -> dict[str, object]:
    cdr3 = "" if cdr3_column is None else _text(row[cdr3_column])
    v_gene = "" if v_gene_column is None else _text(row[v_gene_column])
    j_gene = "" if j_gene_column is None else _text(row[j_gene_column])
    hla = "" if hla_column is None else _text(row[hla_column])
    sequence = _text(row[sequence_column])
    missing_lookup_fields = _missing_lookup_fields(
        sequence_role=sequence_role,
        cdr3=cdr3,
        v_gene=v_gene,
        j_gene=j_gene,
        hla=hla,
    )

    requirement = {
        "requirement_id": f"{row['model_id']}:{sequence_role}",
        "model_id": row["model_id"],
        "candidate_id": row["candidate_id"],
        "target_context": row["target_context"],
        "candidate_tier": row["candidate_tier"],
        "triage_score": int(row["triage_score"]),
        "target_label": row["target_label"],
        "sequence_role": sequence_role,
        "sequence_name": sequence_name,
        "cdr3": cdr3,
        "v_gene": v_gene,
        "j_gene": j_gene,
        "hla": hla,
        "sequence": sequence,
        "has_lookup_fields": not missing_lookup_fields,
        "missing_lookup_fields": "; ".join(missing_lookup_fields),
    }
    return {
        "requirement_id": requirement["requirement_id"],
        "sequence_target_id": _sequence_target_id(requirement),
        **{key: value for key, value in requirement.items() if key != "requirement_id"},
    }


def _structure_model_input_row(
    row: dict[str, object],
    requirements: dict[str, dict[str, object]],
    sequence_by_target: dict[str, dict[str, object]],
) -> dict[str, object]:
    sequences = {}
    missing_inputs = []
    for role, column, label in MODEL_INPUT_SEQUENCE_COLUMNS:
        requirement = requirements.get(role, {})
        filled = sequence_by_target.get(_text(requirement.get("sequence_target_id")), {})
        sequence = _text(filled.get("sequence", requirement.get("sequence", "")))
        sequences[column] = sequence
        if not sequence:
            missing_inputs.append(label)

    peptide = _text(row["peptide"])
    if not peptide:
        missing_inputs.append("peptide")

    hla = _text(row["hla"])
    if not hla:
        missing_inputs.append("HLA allele")

    model_input_id = _model_input_id(row["model_id"])
    is_ready = not missing_inputs

    return {
        "model_id": row["model_id"],
        "model_input_id": model_input_id,
        "candidate_id": row["candidate_id"],
        "target_context": row["target_context"],
        "candidate_tier": row["candidate_tier"],
        "triage_score": int(row["triage_score"]),
        "ls_clone_id": row["ls_clone_id"],
        "ls_epitope": row["ls_epitope"],
        "viral_antigen_species": row["viral_antigen_species"],
        "target_label": row["target_label"],
        "peptide": peptide,
        "hla": hla,
        "cdr3a": row["cdr3a"],
        "trav": row["trav"],
        "traj": row["traj"],
        "cdr3b": row["cdr3b"],
        "trbv": row["trbv"],
        "trbj": row["trbj"],
        "model_input_status": "ready" if is_ready else "missing_inputs",
        "missing_inputs": "; ".join(missing_inputs),
        "alphafold3_json": f"alphafold3/{model_input_id}.json" if is_ready else "",
        "multichain_fasta": f"fasta/{model_input_id}.fasta" if is_ready else "",
        **sequences,
    }


def _tcr_germline_rows(
    tcr_targets: pd.DataFrame,
    sequence_requirements: pd.DataFrame,
) -> list[dict[str, object]]:
    needed_target_ids = set(tcr_targets["sequence_target_id"])
    return [
        segment_row
        for row in sequence_requirements.to_dict("records")
        if row["sequence_target_id"] in needed_target_ids
        for segment_row in _tcr_germline_target_rows(
            sequence_target_id=_text(row["sequence_target_id"]),
            sequence_role=_text(row["sequence_role"]),
            v_gene=_text(row["v_gene"]),
            j_gene=_text(row["j_gene"]),
            model_id=_text(row["model_id"]),
            candidate_id=_text(row["candidate_id"]),
            triage_score=int(row["triage_score"]),
        )
    ]


def _fillable_tcr_targets(sequence_targets: pd.DataFrame) -> pd.DataFrame:
    return sequence_targets.loc[
        sequence_targets["sequence_role"].isin(TCR_SEQUENCE_ROLES)
        & pd.Series(
            [
                _target_has_lookup_fields(row)
                for row in sequence_targets.to_dict("records")
            ],
            index=sequence_targets.index,
        )
    ]


def _tcr_germline_target_rows(
    sequence_target_id: str,
    sequence_role: str,
    v_gene: str,
    j_gene: str,
    model_id: str,
    candidate_id: str,
    triage_score: int,
) -> list[dict[str, object]]:
    if sequence_role == "tcr_alpha_variable":
        chain = "alpha"
        segment_roles = (("trav", v_gene), ("traj", j_gene))
    elif sequence_role == "tcr_beta_variable":
        chain = "beta"
        segment_roles = (("trbv", v_gene), ("trbj", j_gene))
    else:
        return []

    return [
        {
            "sequence_target_id": sequence_target_id,
            "chain": chain,
            "segment_role": segment_role,
            "gene": gene,
            "model_id": model_id,
            "candidate_id": candidate_id,
            "triage_score": triage_score,
        }
        for segment_role, gene in segment_roles
        if gene
    ]


def _tcr_variable_sequence_source_row(
    target: dict[str, object],
    v_source: dict[str, object],
    j_source: dict[str, object],
) -> dict[str, object]:
    cdr3 = _text(target["cdr3"])
    sequence = _assemble_tcr_variable_sequence(
        v_sequence=_text(v_source["sequence"]),
        cdr3=cdr3,
        j_sequence=_text(j_source["sequence"]),
    )
    v_accession = _text(v_source["sequence_accession"])
    j_accession = _text(j_source["sequence_accession"])

    return {
        "sequence_role": target["sequence_role"],
        "sequence_name": target["sequence_name"],
        "cdr3": cdr3,
        "v_gene": target["v_gene"],
        "j_gene": target["j_gene"],
        "hla": "",
        "sequence": sequence,
        "sequence_source": "IMGT/GENE-DB V/J assembly",
        "sequence_accession": f"{v_accession}; {j_accession}",
        "sequence_url": _join_unique(
            pd.Series([v_source["sequence_url"], j_source["sequence_url"]])
        ),
        "curator_notes": (
            f"V prefix from {v_accession} and J suffix from "
            f"{j_accession} joined to observed CDR3 {cdr3}."
        ),
    }


def _tcr_germline_output_row(
    row: dict[str, object],
    source_by_segment: dict[str, dict[str, object]],
) -> dict[str, object]:
    segment_target_id = _tcr_germline_segment_id(row)
    source = source_by_segment.get(segment_target_id, {})

    return {
        "segment_target_id": segment_target_id,
        "chain": row["chain"],
        "segment_role": row["segment_role"],
        "gene": row["gene"],
        "sequence": source.get("sequence", ""),
        "sequence_source": source.get("sequence_source", ""),
        "sequence_accession": source.get("sequence_accession", ""),
        "sequence_url": source.get("sequence_url", ""),
        "curator_notes": source.get("curator_notes", ""),
        "target_count": int(row["target_count"]),
        "model_count": int(row["model_count"]),
        "candidate_count": int(row["candidate_count"]),
        "max_triage_score": int(row["max_triage_score"]),
    }


def _assemble_tcr_variable_sequence(
    v_sequence: str,
    cdr3: str,
    j_sequence: str,
) -> str:
    v_cysteine_index = v_sequence.rfind("C")
    if v_cysteine_index < 0:
        raise ValueError(f"V sequence lacks a conserved CDR3 cysteine: {v_sequence}")

    j_start, j_overlap_size = _longest_suffix_match(cdr3, j_sequence)
    if j_start < 0:
        raise ValueError(f"CDR3 {cdr3} does not overlap J sequence {j_sequence}")

    return f"{v_sequence[:v_cysteine_index]}{cdr3}{j_sequence[j_start + j_overlap_size:]}"


def _longest_suffix_match(query: str, target: str) -> tuple[int, int]:
    for size in range(min(len(query), len(target)), 0, -1):
        suffix = query[-size:]
        start = target.find(suffix)
        if start >= 0:
            return start, size

    return -1, 0


def _tcr_segment_roles(sequence_role: object) -> tuple[str, str]:
    if sequence_role == "tcr_alpha_variable":
        return "trav", "traj"
    if sequence_role == "tcr_beta_variable":
        return "trbv", "trbj"

    raise ValueError(f"Unsupported TCR sequence role: {sequence_role}")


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


def _missing_lookup_fields(
    sequence_role: str,
    cdr3: str,
    v_gene: str,
    j_gene: str,
    hla: str,
) -> list[str]:
    if sequence_role in {"tcr_alpha_variable", "tcr_beta_variable"}:
        missing = []
        if not cdr3:
            missing.append("CDR3")
        if not v_gene:
            missing.append("V gene")
        if not j_gene:
            missing.append("J gene")
        return missing

    if sequence_role == "hla_class_i_heavy_chain" and not hla:
        return ["HLA allele"]

    return []


def _sequence_target_key(row: pd.Series | dict[str, object]) -> str:
    if not _bool(row["has_lookup_fields"]):
        return _text(row["requirement_id"])

    sequence_role = _text(row["sequence_role"])
    if sequence_role in {"tcr_alpha_variable", "tcr_beta_variable"}:
        values = (sequence_role, row["cdr3"], row["v_gene"], row["j_gene"])
    elif sequence_role == "hla_class_i_heavy_chain":
        values = (sequence_role, row["hla"])
    else:
        values = (sequence_role,)

    return "\x1f".join(_text(value) for value in values)


def _sequence_sources_by_target_id(
    sequence_sources: pd.DataFrame | None,
) -> dict[str, dict[str, object]]:
    if sequence_sources is None or sequence_sources.empty:
        return {}

    sources = {}
    for source in sequence_sources.to_dict("records"):
        row = _sequence_source_row(source)
        sequence_target_id = _text(row["sequence_target_id"])
        if sequence_target_id in sources:
            raise ValueError(f"Duplicate sequence source target: {sequence_target_id}")
        sources[sequence_target_id] = row

    return sources


def _sequence_requirements_by_model(
    sequence_requirements: pd.DataFrame,
) -> dict[str, dict[str, dict[str, object]]]:
    if sequence_requirements.empty:
        return {}

    requirements: dict[str, dict[str, dict[str, object]]] = {}
    for row in sequence_requirements.to_dict("records"):
        model_id = _text(row["model_id"])
        sequence_role = _text(row["sequence_role"])
        requirements.setdefault(model_id, {})
        if sequence_role in requirements[model_id]:
            raise ValueError(
                f"Duplicate model sequence requirement: {model_id} {sequence_role}"
            )

        requirements[model_id][sequence_role] = row

    return requirements


def _filled_sequences_by_target_id(
    sequence_fill_template: pd.DataFrame,
) -> dict[str, dict[str, object]]:
    if sequence_fill_template.empty:
        return {}

    sequences = {}
    for row in sequence_fill_template.to_dict("records"):
        sequence_target_id = _text(row["sequence_target_id"])
        if sequence_target_id in sequences:
            raise ValueError(f"Duplicate sequence fill target: {sequence_target_id}")

        sequences[sequence_target_id] = row

    return sequences


def _tcr_germline_sources_by_segment_id(
    germline_sources: pd.DataFrame | None,
) -> dict[str, dict[str, object]]:
    if germline_sources is None or germline_sources.empty:
        return {}

    sources = {}
    for source in germline_sources.to_dict("records"):
        row = _tcr_germline_source_row(source)
        segment_target_id = _tcr_germline_segment_id(row)
        if segment_target_id in sources:
            raise ValueError(f"Duplicate TCR germline source: {segment_target_id}")

        sources[segment_target_id] = row

    return sources


def _tcr_germline_segment_source(
    sources: dict[str, dict[str, object]],
    segment_role: str,
    gene: str,
) -> dict[str, object]:
    segment_target_id = _tcr_germline_segment_id(
        {"segment_role": segment_role, "gene": gene}
    )

    try:
        return sources[segment_target_id]
    except KeyError:
        raise ValueError(
            f"Missing TCR germline segment source: {segment_role} {gene}"
        ) from None


def _tcr_germline_source_row(row: dict[str, object]) -> dict[str, object]:
    return {
        "chain": _text(row["chain"]),
        "segment_role": _text(row["segment_role"]),
        "gene": _text(row["gene"]),
        "sequence": _text(row["sequence"]),
        "sequence_source": _text(row["sequence_source"]),
        "sequence_accession": _text(row["sequence_accession"]),
        "sequence_url": _text(row["sequence_url"]),
        "curator_notes": _text(row["curator_notes"]),
    }


def _sequence_source_row(row: dict[str, object]) -> dict[str, object]:
    sequence_role = _text(row["sequence_role"])
    cdr3 = _text(row["cdr3"])
    v_gene = _text(row["v_gene"])
    j_gene = _text(row["j_gene"])
    hla = _text(row["hla"])

    source = {
        "sequence_role": sequence_role,
        "sequence_name": _text(row["sequence_name"]),
        "cdr3": cdr3,
        "v_gene": v_gene,
        "j_gene": j_gene,
        "hla": hla,
        "sequence": _text(row["sequence"]),
        "sequence_source": _text(row["sequence_source"]),
        "sequence_accession": _text(row["sequence_accession"]),
        "sequence_url": _text(row["sequence_url"]),
        "curator_notes": _text(row["curator_notes"]),
        "has_lookup_fields": True,
        "requirement_id": "",
    }
    return {
        "sequence_target_id": _sequence_target_id(source),
        **source,
    }


def _target_has_lookup_fields(row: dict[str, object]) -> bool:
    if "has_lookup_fields" in row:
        return _bool(row["has_lookup_fields"])

    return _text(row.get("fill_status", "")) != "blocked_lookup_fields"


def _sequence_fill_status(sequence: str, has_lookup_fields: bool) -> str:
    if sequence:
        return "filled"
    if has_lookup_fields:
        return "needs_sequence"

    return "blocked_lookup_fields"


def _sequence_target_id(row: pd.Series | dict[str, object]) -> str:
    return f"structure_sequence:{_target_digest(row)}"


def _tcr_germline_segment_id(row: pd.Series | dict[str, object]) -> str:
    values = (_text(row["segment_role"]), _text(row["gene"]))
    digest = hashlib.sha1("\x1f".join(values).encode()).hexdigest()[:12]
    return f"tcr_germline:{digest}"


def _target_digest(row: pd.Series | dict[str, object]) -> str:
    return hashlib.sha1(_sequence_target_key(row).encode()).hexdigest()[:12]


def _target_sequence_name(row: pd.Series) -> str:
    sequence_role = _text(row["sequence_role"])
    cdr3 = _text(row["cdr3"])
    v_gene = _text(row["v_gene"])
    j_gene = _text(row["j_gene"])

    if sequence_role in {"tcr_alpha_variable", "tcr_beta_variable"} and cdr3:
        return f"{v_gene}/{j_gene} {cdr3}"
    if sequence_role == "hla_class_i_heavy_chain":
        return _text(row["hla"])

    return _text(row["sequence_name"])


def _model_input_chain_sequences(
    row: pd.Series | dict[str, object],
) -> tuple[tuple[str, str, str], ...]:
    sequences = []
    missing = []
    for chain_id, column, label in MODEL_INPUT_CHAIN_COLUMNS:
        sequence = _text(row[column])
        if sequence:
            sequences.append((chain_id, sequence, label))
        else:
            missing.append(label)

    if missing:
        raise ValueError(f"Missing model input sequences: {'; '.join(missing)}")

    return tuple(sequences)


def _model_input_id(model_id: object) -> str:
    normalized = re.sub(r"[^A-Za-z0-9]+", "_", _text(model_id)).strip("_").lower()
    return normalized or "model_input"


def _boltz_download_status(
    run_dir: Path,
    run_json_path: Path,
    metrics_json_path: Path,
    predicted_cif: Path | None,
    pae_npz: Path | None,
) -> str:
    if not run_dir.exists():
        return "missing_run_dir"

    missing = []
    if not run_json_path.exists():
        missing.append("run_json")
    if not metrics_json_path.exists():
        missing.append("metrics_json")
    if predicted_cif is None:
        missing.append("predicted_cif")
    if pae_npz is None:
        missing.append("pae_npz")

    if missing:
        return "missing_" + "_".join(missing)

    return "downloaded"


def _boltz_error(error: object) -> str:
    if error is None:
        return ""
    if isinstance(error, str):
        return error
    if isinstance(error, dict):
        code = _text(error.get("code", ""))
        message = _text(error.get("message", ""))
        return ": ".join(part for part in (code, message) if part)

    return str(error)


def _read_json(path: Path) -> dict[str, object]:
    if not path.exists():
        return {}

    with path.open(encoding="utf-8") as handle:
        data = json.load(handle)

    if not isinstance(data, dict):
        raise TypeError(f"Expected a JSON object in {path}")

    return data


def _first_file(directory: Path, pattern: str) -> Path | None:
    try:
        return next(path for path in sorted(directory.glob(pattern)) if path.is_file())
    except StopIteration:
        return None


def _existing_path(path: Path) -> str:
    return path.as_posix() if path.exists() else ""


def _wrap_sequence(sequence: str, width: int = 80) -> str:
    return "\n".join(sequence[index : index + width] for index in range(0, len(sequence), width))


def _first_text(values: pd.Series) -> str:
    for value in values:
        text = _text(value)
        if text:
            return text

    return ""


def _join_unique(values: pd.Series) -> str:
    return "; ".join(sorted({text for value in values if (text := _text(value))}))


def _model_missing_inputs(
    target_context: str,
    has_paired_cdr3: bool,
    has_tcr_gene_calls: bool,
    has_pmhc_names: bool,
    has_full_tcr_sequences: bool,
    has_hla_sequence: bool,
    has_b2m_sequence: bool,
) -> str:
    missing = []
    target_name = "LS" if target_context == "ls" else "viral"
    if not has_paired_cdr3:
        missing.append(f"{target_name} paired CDR3-alpha/beta")
    if not has_tcr_gene_calls:
        missing.append(f"{target_name} alpha/beta V/J gene calls")
    if not has_pmhc_names:
        missing.append(f"{target_name} peptide/HLA names")
    if not has_full_tcr_sequences:
        missing.append(f"{target_name} full alpha/beta variable-domain sequences")
    if not has_hla_sequence:
        missing.append("HLA protein sequence")
    if not has_b2m_sequence:
        missing.append("beta-2-microglobulin sequence")

    return "; ".join(missing)


def _has_all(row: dict[str, object], columns: tuple[str, ...]) -> bool:
    return all(_text(row[column]) for column in columns)


def _has_all_values(*values: str) -> bool:
    return all(values)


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


def _optional_text(row: dict[str, object], column: str) -> str:
    return _text(row[column]) if column in row else ""
