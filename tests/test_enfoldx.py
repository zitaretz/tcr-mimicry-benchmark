from __future__ import annotations

import pandas as pd
import pytest

from tcrmimicry.enfoldx import (
    ENFOLDX_STITCHR_COLUMNS,
    ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS,
    build_enfoldx_stitchr_input,
    build_enfoldx_top_boltz_manifest,
)


def test_build_enfoldx_top_boltz_manifest_keeps_supported_observed_and_decoys() -> None:
    manifest = build_enfoldx_top_boltz_manifest(
        evidence_atlas=_evidence_atlas(),
        cross_dock_batches=[_cross_dock_batch(), _deng_cross_dock_batch()],
        decoy_batches=[_decoy_batch()],
        top_n=2,
    )

    assert list(manifest.columns) == list(ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS)
    assert manifest["selected_candidate_id"].unique().tolist() == [
        "candidate:supported",
        "candidate:deng",
    ]
    assert manifest["complex_kind"].tolist() == [
        "observed_cross_dock",
        "observed_cross_dock",
        "wrong_pmhc_decoy",
    ]

    observed = manifest.iloc[0]
    assert observed["model_candidate_id"] == "candidate:supported"
    assert observed["model_input_id"] == "supported_ls_tcr_on_viral_pmhc"
    assert observed["decoy_kind"] == ""
    assert observed["decoy_rank"] == ""
    assert not observed["enfoldx_ready"]
    assert observed["requires_stitchr"]

    decoy = manifest.iloc[2]
    assert decoy["model_candidate_id"] == "decoy:one"
    assert decoy["decoy_kind"] == "ls_tcr_on_decoy_viral_pmhc"
    assert decoy["decoy_rank"] == 1
    assert decoy["target_pmhc_candidate_id"] == "candidate:wrong"


def test_build_enfoldx_top_boltz_manifest_can_skip_decoys() -> None:
    manifest = build_enfoldx_top_boltz_manifest(
        evidence_atlas=_evidence_atlas(),
        cross_dock_batches=[_cross_dock_batch()],
        decoy_batches=[_decoy_batch()],
        top_n=1,
        include_decoys=False,
    )

    assert manifest["complex_kind"].tolist() == ["observed_cross_dock"]


def test_build_enfoldx_top_boltz_manifest_returns_empty_schema() -> None:
    manifest = build_enfoldx_top_boltz_manifest(
        evidence_atlas=pd.DataFrame(),
        cross_dock_batches=[],
        decoy_batches=[],
    )

    assert manifest.empty
    assert list(manifest.columns) == list(ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS)


def test_build_enfoldx_top_boltz_manifest_rejects_invalid_limits() -> None:
    with pytest.raises(ValueError, match="top_n"):
        build_enfoldx_top_boltz_manifest(
            evidence_atlas=_evidence_atlas(),
            cross_dock_batches=[],
            decoy_batches=[],
            top_n=0,
        )


def test_build_enfoldx_stitchr_input_deduplicates_source_tcrs() -> None:
    manifest = build_enfoldx_top_boltz_manifest(
        evidence_atlas=_evidence_atlas(),
        cross_dock_batches=[_cross_dock_batch()],
        decoy_batches=[_decoy_batch()],
        top_n=1,
    )

    stitchr_input = build_enfoldx_stitchr_input(manifest)

    assert list(stitchr_input.columns) == list(ENFOLDX_STITCHR_COLUMNS)
    assert len(stitchr_input) == 1
    assert {
        "TCR_name": "supported_ls",
        "TRAV": "TRAV17",
        "TRAJ": "TRAJ45",
        "TRA_CDR3": "CATDANMYSGGGADGLTF",
        "TRBV": "TRBV9",
        "TRBJ": "TRBJ2-7",
        "TRB_CDR3": "CASSVAAGSSYEQYF",
    }.items() <= stitchr_input.iloc[0].to_dict().items()


def _evidence_atlas() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _evidence_row("candidate:late", 3),
            _evidence_row("candidate:unsupported", 2, "observed_contested"),
            _evidence_row("candidate:supported", 1),
            _evidence_row("candidate:deng", 2),
        ]
    )


def _evidence_row(
    candidate_id: str,
    evidence_rank: int,
    support_call: str = "observed_beats_decoys",
) -> dict[str, object]:
    return {
        "evidence_rank": evidence_rank,
        "support_call": support_call,
        "structure_selection_rank": evidence_rank + 10,
        "candidate_id": candidate_id,
    }


def _cross_dock_batch() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _batch_row(
                "supported_ls_tcr_on_viral_pmhc",
                "candidate:supported",
                source_tcr_model_input_id="supported_ls",
            ),
            _batch_row("late_ls_tcr_on_viral_pmhc", "candidate:late"),
            _batch_row("unsupported_ls_tcr_on_viral_pmhc", "candidate:unsupported"),
        ]
    )


def _deng_cross_dock_batch() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _batch_row(
                "deng_ls_tcr_on_viral_pmhc",
                "candidate:deng",
                batch_name="deng_boltz_cross_dock",
            )
        ]
    )


def _decoy_batch() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _batch_row(
                "decoy_one",
                "decoy:one",
                decoy_kind="ls_tcr_on_decoy_viral_pmhc",
                decoy_rank=1,
                source_candidate_id="candidate:supported",
                target_pmhc_candidate_id="candidate:wrong",
                source_tcr_model_input_id="supported_ls",
            )
        ]
    )


def _batch_row(
    model_input_id: str,
    candidate_id: str,
    batch_name: str = "first_boltz_cross_dock",
    decoy_kind: str | None = None,
    decoy_rank: int | None = None,
    source_candidate_id: str | None = None,
    target_pmhc_candidate_id: str | None = None,
    source_tcr_model_input_id: str = "source_ls",
) -> dict[str, object]:
    row = {
        "model_input_id": model_input_id,
        "candidate_id": candidate_id,
        "batch_name": batch_name,
        "boltz_run_name": f"{batch_name}__{model_input_id}",
        "boltz_json": f"{batch_name}/{model_input_id}.json",
        "target_context": "ls_tcr_on_viral_pmhc",
        "source_tcr_context": "ls",
        "target_pmhc_context": "viral",
        "source_tcr_model_input_id": source_tcr_model_input_id,
        "target_pmhc_model_input_id": "target_viral",
        "ls_clone_id": "duzagac_2026:RNF43-3_C5",
        "ls_epitope": "RNF43-3",
        "viral_antigen_species": "YFV",
        "source_tcr_label": "RNF43-3",
        "target_label": "RNF43-3 TCR on YFV pMHC",
        "hla": "HLA-A*02:01",
        "peptide": "LLWNGPMAV",
        "trav": "TRAV17",
        "traj": "TRAJ45",
        "cdr3a": "CATDANMYSGGGADGLTF",
        "trbv": "TRBV9",
        "trbj": "TRBJ2-7",
        "cdr3b": "CASSVAAGSSYEQYF",
        "tcr_alpha_variable_sequence": "AAAACATDANMYSGGGADGLTF",
        "tcr_beta_variable_sequence": "BBBBCASSVAAGSSYEQYF",
        "hla_sequence": "HHHH",
        "b2m_sequence": "BBBB",
    }
    if decoy_kind is not None:
        row |= {
            "decoy_kind": decoy_kind,
            "decoy_rank": decoy_rank,
            "source_candidate_id": source_candidate_id,
            "target_pmhc_candidate_id": target_pmhc_candidate_id,
            "target_pmhc_label": "SARS-CoV-2",
        }
    return row
