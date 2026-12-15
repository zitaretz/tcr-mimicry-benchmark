from __future__ import annotations

import pandas as pd
import pytest

from tcrmimicry.enfoldx import (
    ENFOLDX_COMPLEX_COLUMNS,
    ENFOLDX_FOLD_INPUT_STATUS_COLUMNS,
    ENFOLDX_FULL_LENGTH_STATUS_COLUMNS,
    ENFOLDX_FULL_LENGTH_TCR_COLUMNS,
    ENFOLDX_MSA_CHAIN_COLUMNS,
    ENFOLDX_STITCHR_COLUMNS,
    ENFOLDX_TOP_BOLTZ_MANIFEST_COLUMNS,
    build_enfoldx_complex_csv,
    build_enfoldx_fold_input_status,
    build_enfoldx_full_length_status,
    build_enfoldx_full_length_tcrs,
    build_enfoldx_msa_chain_map,
    build_enfoldx_stitchr_input,
    build_enfoldx_top_boltz_manifest,
    build_thimble_command,
    enfoldx_fold_af3_payload,
    enfoldx_msa_af3_payload,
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


def test_build_enfoldx_full_length_status_builds_ready_complex_csv() -> None:
    manifest = build_enfoldx_top_boltz_manifest(
        evidence_atlas=_evidence_atlas(),
        cross_dock_batches=[_cross_dock_batch()],
        decoy_batches=[],
        top_n=1,
    )

    status = build_enfoldx_full_length_status(
        manifest,
        pd.DataFrame(
            [
                {
                    "TCR_name": "supported_ls",
                    "TRA_aa": "AAAAACATDANMYSGGGADGLTFFFFF",
                    "TRB_aa": "BBBBBCASSVAAGSSYEQYFYYYYY",
                }
            ]
        ),
    )
    enfoldx = build_enfoldx_complex_csv(status)

    assert list(status.columns) == list(ENFOLDX_FULL_LENGTH_STATUS_COLUMNS)
    assert status["enfoldx_ready"].tolist() == [True]
    assert status["blocked_reason"].tolist() == [""]
    assert list(enfoldx.columns) == list(ENFOLDX_COMPLEX_COLUMNS)
    assert enfoldx.to_dict("records") == [
        {
            "complex_id": "supported_ls_tcr_on_viral_pmhc",
            "TRA_aa": "AAAAACATDANMYSGGGADGLTFFFFF",
            "TRA_CDR3": "CATDANMYSGGGADGLTF",
            "TRB_aa": "BBBBBCASSVAAGSSYEQYFYYYYY",
            "TRB_CDR3": "CASSVAAGSSYEQYF",
            "M_aa": "HHHH",
            "peptide": "LLWNGPMAV",
        }
    ]


def test_build_enfoldx_full_length_status_blocks_missing_or_mismatched_tcrs() -> None:
    manifest = build_enfoldx_top_boltz_manifest(
        evidence_atlas=_evidence_atlas(),
        cross_dock_batches=[_cross_dock_batch()],
        decoy_batches=[],
        top_n=1,
    )

    status = build_enfoldx_full_length_status(
        manifest,
        pd.DataFrame(
            [
                {
                    "TCR_name": "supported_ls",
                    "TRA_aa": "wrong_alpha",
                    "TRB_aa": "",
                }
            ]
        ),
    )

    assert status["enfoldx_ready"].tolist() == [False]
    assert status["blocked_reason"].tolist() == [
        "TRA_CDR3 absent from TRA_aa; missing full-length TRB"
    ]
    assert build_enfoldx_complex_csv(status).empty


def test_build_enfoldx_full_length_status_accepts_custom_columns() -> None:
    manifest = build_enfoldx_top_boltz_manifest(
        evidence_atlas=_evidence_atlas(),
        cross_dock_batches=[_cross_dock_batch()],
        decoy_batches=[],
        top_n=1,
    )

    status = build_enfoldx_full_length_status(
        manifest,
        pd.DataFrame(
            [
                {
                    "name": "supported_ls",
                    "alpha": "AAAAACATDANMYSGGGADGLTFFFFF",
                    "beta": "BBBBBCASSVAAGSSYEQYFYYYYY",
                }
            ]
        ),
        tcr_name_column="name",
        tra_aa_column="alpha",
        trb_aa_column="beta",
    )

    assert status["enfoldx_ready"].tolist() == [True]


def test_build_enfoldx_full_length_status_rejects_bad_full_length_tables() -> None:
    manifest = build_enfoldx_top_boltz_manifest(
        evidence_atlas=_evidence_atlas(),
        cross_dock_batches=[_cross_dock_batch()],
        decoy_batches=[],
        top_n=1,
    )

    with pytest.raises(ValueError, match="Missing full-length TCR columns"):
        build_enfoldx_full_length_status(
            manifest,
            pd.DataFrame([{"TCR_name": "supported_ls"}]),
        )

    with pytest.raises(ValueError, match="duplicate TCR_name"):
        build_enfoldx_full_length_status(
            manifest,
            pd.DataFrame(
                [
                    {"TCR_name": "supported_ls", "TRA_aa": "a", "TRB_aa": "b"},
                    {"TCR_name": " supported_ls ", "TRA_aa": "a", "TRB_aa": "b"},
                ]
            ),
        )


def test_build_enfoldx_full_length_status_returns_empty_schema() -> None:
    status = build_enfoldx_full_length_status(pd.DataFrame(), pd.DataFrame())

    assert status.empty
    assert list(status.columns) == list(ENFOLDX_FULL_LENGTH_STATUS_COLUMNS)
    assert build_enfoldx_complex_csv(status).empty


def test_build_enfoldx_full_length_tcrs_normalizes_thimble_output() -> None:
    full_length_tcrs = build_enfoldx_full_length_tcrs(
        pd.DataFrame(
            [
                {
                    "TCR_name": "supported_ls",
                    "TRA_aa": " AAAAACATDANMYSGGGADGLTFFFFF ",
                    "TRB_aa": "BBBBBCASSVAAGSSYEQYFYYYYY",
                    "Warnings/Errors": "",
                }
            ]
        )
    )

    assert list(full_length_tcrs.columns) == list(ENFOLDX_FULL_LENGTH_TCR_COLUMNS)
    assert full_length_tcrs.to_dict("records") == [
        {
            "TCR_name": "supported_ls",
            "TRA_aa": "AAAAACATDANMYSGGGADGLTFFFFF",
            "TRB_aa": "BBBBBCASSVAAGSSYEQYFYYYYY",
        }
    ]


def test_build_enfoldx_full_length_tcrs_accepts_custom_columns() -> None:
    full_length_tcrs = build_enfoldx_full_length_tcrs(
        pd.DataFrame(
            [
                {
                    "name": "supported_ls",
                    "TRA amino acid": "AAAAACATDANMYSGGGADGLTFFFFF",
                    "TRB amino acid": "BBBBBCASSVAAGSSYEQYFYYYYY",
                }
            ]
        ),
        tcr_name_column="name",
        tra_aa_column="TRA amino acid",
        trb_aa_column="TRB amino acid",
    )

    assert full_length_tcrs["TCR_name"].tolist() == ["supported_ls"]
    assert full_length_tcrs["TRA_aa"].tolist() == ["AAAAACATDANMYSGGGADGLTFFFFF"]
    assert full_length_tcrs["TRB_aa"].tolist() == ["BBBBBCASSVAAGSSYEQYFYYYYY"]


def test_build_enfoldx_full_length_tcrs_rejects_invalid_thimble_output() -> None:
    with pytest.raises(ValueError, match="Missing thimble output columns"):
        build_enfoldx_full_length_tcrs(pd.DataFrame([{"TCR_name": "supported_ls"}]))

    with pytest.raises(ValueError, match="duplicate TCR_name"):
        build_enfoldx_full_length_tcrs(
            pd.DataFrame(
                [
                    {
                        "TCR_name": " supported_ls ",
                        "TRA_aa": "AAAAACATDANMYSGGGADGLTFFFFF",
                        "TRB_aa": "BBBBBCASSVAAGSSYEQYFYYYYY",
                    },
                    {
                        "TCR_name": "supported_ls",
                        "TRA_aa": "AAAAACATDANMYSGGGADGLTFFFFF",
                        "TRB_aa": "BBBBBCASSVAAGSSYEQYFYYYYY",
                    },
                ]
            )
        )


def test_build_thimble_command_uses_paired_human_receptor() -> None:
    command = build_thimble_command(
        stitchr_input_path="input.tsv",
        thimble_output_path="thimble.tsv",
    )

    assert command == [
        "thimble",
        "-in",
        "input.tsv",
        "-o",
        "thimble.tsv",
        "-s",
        "HUMAN",
        "-r",
        "ab",
    ]


def test_build_enfoldx_msa_chain_map_deduplicates_by_chain_role() -> None:
    chain_map = build_enfoldx_msa_chain_map(
        pd.DataFrame(
            [
                {
                    "TRA_aa": " ALPHA1 ",
                    "TRB_aa": "BETA1",
                    "M_aa": "MHC1",
                    "peptide": "PEP1",
                },
                {
                    "TRA_aa": "ALPHA2",
                    "TRB_aa": "BETA1",
                    "M_aa": "MHC1",
                    "peptide": "PEP2",
                },
            ]
        )
    )

    assert list(chain_map.columns) == list(ENFOLDX_MSA_CHAIN_COLUMNS)
    assert chain_map.to_dict("records") == [
        {"ID": "alpha_0", "SEQ": "ALPHA1"},
        {"ID": "alpha_1", "SEQ": "ALPHA2"},
        {"ID": "beta_0", "SEQ": "BETA1"},
        {"ID": "mhc_0", "SEQ": "MHC1"},
    ]


def test_build_enfoldx_msa_chain_map_rejects_bad_complexes() -> None:
    with pytest.raises(ValueError, match="Missing enFoldX complex columns"):
        build_enfoldx_msa_chain_map(pd.DataFrame([{"TRA_aa": "ALPHA"}]))

    with pytest.raises(ValueError, match="empty values"):
        build_enfoldx_msa_chain_map(
            pd.DataFrame(
                [
                    {
                        "TRA_aa": "ALPHA",
                        "TRB_aa": "",
                        "M_aa": "MHC1",
                        "peptide": "PEP1",
                    },
                ]
            )
        )


def test_build_enfoldx_msa_chain_map_returns_empty_schema() -> None:
    chain_map = build_enfoldx_msa_chain_map(pd.DataFrame())

    assert chain_map.empty
    assert list(chain_map.columns) == list(ENFOLDX_MSA_CHAIN_COLUMNS)


def test_enfoldx_msa_af3_payload_builds_single_chain_json() -> None:
    payload = enfoldx_msa_af3_payload("alpha_0", "ALPHASEQ")

    assert payload == {
        "name": "alpha_0",
        "modelSeeds": [1],
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": "ALPHASEQ",
                }
            }
        ],
        "dialect": "alphafold3",
        "version": 1,
    }


def test_build_enfoldx_fold_input_status_flags_ready_and_missing_msa_outputs() -> None:
    status = build_enfoldx_fold_input_status(
        _enfoldx_complexes(),
        _enfoldx_msa_chain_map(),
        {"alpha_0", "beta_0", "mhc_0"},
    )

    assert list(status.columns) == list(ENFOLDX_FOLD_INPUT_STATUS_COLUMNS)
    assert status.to_dict("records") == [
        {
            "complex_id": "complex_1",
            "fold_json": "complex_1.json",
            "alpha_msa_id": "alpha_0",
            "beta_msa_id": "beta_0",
            "mhc_msa_id": "mhc_0",
            "fold_input_ready": True,
            "blocked_reason": "",
        },
        {
            "complex_id": "complex_2",
            "fold_json": "complex_2.json",
            "alpha_msa_id": "alpha_0",
            "beta_msa_id": "beta_1",
            "mhc_msa_id": "mhc_0",
            "fold_input_ready": False,
            "blocked_reason": "missing beta MSA beta_1",
        },
    ]


def test_build_enfoldx_fold_input_status_blocks_missing_chain_map_rows() -> None:
    status = build_enfoldx_fold_input_status(
        _enfoldx_complexes().head(1),
        _enfoldx_msa_chain_map().loc[
            lambda df: ~df["ID"].eq("mhc_0"),
        ],
        {"alpha_0", "beta_0"},
    )

    assert status["fold_input_ready"].tolist() == [False]
    assert status["blocked_reason"].tolist() == ["M_aa absent from chain map"]


def test_build_enfoldx_fold_input_status_rejects_bad_tables() -> None:
    with pytest.raises(ValueError, match="Missing enFoldX complex columns"):
        build_enfoldx_fold_input_status(
            pd.DataFrame([{"complex_id": "complex_1"}]),
            _enfoldx_msa_chain_map(),
            set(),
        )

    with pytest.raises(ValueError, match="duplicate complex_id"):
        build_enfoldx_fold_input_status(
            pd.DataFrame(
                [
                    {
                        "complex_id": "complex_1",
                        "TRA_aa": "ALPHA",
                        "TRB_aa": "BETA",
                        "M_aa": "MHC",
                        "peptide": "PEP",
                    },
                    {
                        "complex_id": " complex_1 ",
                        "TRA_aa": "ALPHA",
                        "TRB_aa": "BETA",
                        "M_aa": "MHC",
                        "peptide": "PEP",
                    },
                ]
            ),
            _enfoldx_msa_chain_map(),
            set(),
        )

    with pytest.raises(ValueError, match="duplicate SEQ"):
        build_enfoldx_fold_input_status(
            _enfoldx_complexes(),
            pd.DataFrame(
                [
                    {"ID": "alpha_0", "SEQ": "ALPHA"},
                    {"ID": "alpha_1", "SEQ": "ALPHA"},
                ]
            ),
            set(),
        )


def test_build_enfoldx_fold_input_status_returns_empty_schema() -> None:
    status = build_enfoldx_fold_input_status(
        pd.DataFrame(),
        _enfoldx_msa_chain_map(),
        set(),
    )

    assert status.empty
    assert list(status.columns) == list(ENFOLDX_FOLD_INPUT_STATUS_COLUMNS)


def test_enfoldx_fold_af3_payload_builds_full_complex_json() -> None:
    payload = enfoldx_fold_af3_payload(
        {
            "complex_id": "complex_1",
            "TRA_aa": "ALPHA",
            "TRB_aa": "BETA",
            "M_aa": "MHC",
            "peptide": "PEP",
        },
        alpha_msa={
            "sequence": "ALPHA",
            "unpairedMsa": ">alpha\nALPHA",
            "templates": [{"mmcif": "alpha"}],
        },
        beta_msa={"sequence": "BETA"},
        mhc_msa={"sequence": "MHC", "unpairedMsa": ">mhc\nMHC"},
        model_seeds=(1, 2),
    )

    assert payload["name"] == "complex_1"
    assert payload["modelSeeds"] == [1, 2]
    assert payload["dialect"] == "alphafold3"
    assert payload["version"] == 2
    assert [item["protein"]["id"] for item in payload["sequences"]] == [
        "A",
        "B",
        "P",
        "M",
    ]
    alpha, beta, peptide, mhc = payload["sequences"]
    assert alpha["protein"]["unpairedMsa"] == ">alpha\nALPHA"
    assert alpha["protein"]["templates"] == [{"mmcif": "alpha"}]
    assert beta["protein"]["unpairedMsa"] == ""
    assert beta["protein"]["templates"] == []
    assert peptide["protein"]["sequence"] == "PEP"
    assert peptide["protein"]["unpairedMsa"] == ""
    assert peptide["protein"]["templates"] == []
    assert mhc["protein"]["unpairedMsa"] == ">mhc\nMHC"


def test_enfoldx_fold_af3_payload_rejects_mismatched_msa() -> None:
    with pytest.raises(ValueError, match="MSA sequence mismatch"):
        enfoldx_fold_af3_payload(
            {
                "complex_id": "complex_1",
                "TRA_aa": "ALPHA",
                "TRB_aa": "BETA",
                "M_aa": "MHC",
                "peptide": "PEP",
            },
            alpha_msa={"sequence": "WRONG"},
            beta_msa={"sequence": "BETA"},
            mhc_msa={"sequence": "MHC"},
        )


def _evidence_atlas() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _evidence_row("candidate:late", 3),
            _evidence_row("candidate:unsupported", 2, "observed_contested"),
            _evidence_row("candidate:supported", 1),
            _evidence_row("candidate:deng", 2),
        ]
    )


def _enfoldx_complexes() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "complex_id": "complex_1",
                "TRA_aa": "ALPHA",
                "TRB_aa": "BETA1",
                "M_aa": "MHC",
                "peptide": "PEP1",
            },
            {
                "complex_id": "complex_2",
                "TRA_aa": "ALPHA",
                "TRB_aa": "BETA2",
                "M_aa": "MHC",
                "peptide": "PEP2",
            },
        ]
    )


def _enfoldx_msa_chain_map() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"ID": "alpha_0", "SEQ": "ALPHA"},
            {"ID": "beta_0", "SEQ": "BETA1"},
            {"ID": "beta_1", "SEQ": "BETA2"},
            {"ID": "mhc_0", "SEQ": "MHC"},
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
