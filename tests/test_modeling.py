import json
from pathlib import Path

import pandas as pd
import pytest

from tcrmimicry.modeling import (
    BOLTZ_CROSS_DOCK_BATCH_COLUMNS,
    BOLTZ_DECOY_BATCH_COLUMNS,
    BOLTZ_DECOY_RUN_SUMMARY_COLUMNS,
    BOLTZ_DECOY_SUBMIT_BATCH_COLUMNS,
    BOLTZ_RUN_SUMMARY_COLUMNS,
    BOLTZ_STRUCTURE_BATCH_COLUMNS,
    DENG_PRIORITY_BOLTZ_BATCH_COLUMNS,
    DENG_PRIORITY_BOLTZ_DECOY_PAIR_COLUMNS,
    DENG_PRIORITY_BOLTZ_RUN_SUMMARY_COLUMNS,
    STRUCTURE_MODEL_INPUT_COLUMNS,
    STRUCTURE_MODEL_PLAN_COLUMNS,
    STRUCTURE_READINESS_COLUMNS,
    STRUCTURE_SEQUENCE_FILL_TEMPLATE_COLUMNS,
    STRUCTURE_SEQUENCE_REQUIREMENT_COLUMNS,
    STRUCTURE_SEQUENCE_SOURCE_COLUMNS,
    STRUCTURE_SEQUENCE_TARGET_COLUMNS,
    STRUCTURE_SEQUENCE_TARGET_SUMMARY_COLUMNS,
    TCR_GERMLINE_SOURCE_COLUMNS,
    TCR_GERMLINE_TARGET_COLUMNS,
    alphafold3_model_input,
    boltz_structure_payload,
    build_boltz_cross_dock_batch,
    build_boltz_decoy_batch,
    build_boltz_decoy_run_summary,
    build_boltz_decoy_submit_batch,
    build_boltz_run_summary,
    build_boltz_structure_batch,
    build_deng_priority_boltz_batch,
    build_deng_priority_boltz_decoy_pairs,
    build_deng_priority_boltz_run_summary,
    build_structure_model_inputs,
    build_structure_model_plan,
    build_structure_readiness,
    build_structure_sequence_fill_template,
    build_structure_sequence_requirements,
    build_structure_sequence_target_summary,
    build_structure_sequence_targets,
    build_tcr_germline_targets,
    build_tcr_variable_sequence_sources,
    multichain_fasta_model_input,
)


def test_build_structure_readiness_summarizes_modeling_inputs() -> None:
    readiness = build_structure_readiness(_candidate_shortlist())

    assert list(readiness.columns) == list(STRUCTURE_READINESS_COLUMNS)
    assert readiness["candidate_id"].tolist() == ["candidate:paired", "candidate:beta"]

    paired = readiness.iloc[0]
    assert paired["chain_context_level"] == "paired_cdr3_with_vj"
    assert paired["has_ls_paired_cdr3"]
    assert paired["has_viral_paired_cdr3"]
    assert paired["has_ls_tcr_gene_calls"]
    assert paired["has_viral_tcr_gene_calls"]
    assert paired["has_pmhc_names"]
    assert not paired["tcr_pmhc_model_ready"]
    assert paired["missing_inputs"] == (
        "full alpha/beta variable-domain sequences; HLA protein sequence"
    )

    beta_only = readiness.iloc[1]
    assert beta_only["chain_context_level"] == "beta_cdr3"
    assert not beta_only["same_hla"]
    assert not beta_only["has_viral_paired_cdr3"]
    assert not beta_only["has_viral_tcr_gene_calls"]
    assert "same HLA viral reference" in beta_only["missing_inputs"]
    assert "viral paired CDR3-alpha/beta" in beta_only["missing_inputs"]


def test_build_structure_readiness_returns_empty_schema_without_candidates() -> None:
    readiness = build_structure_readiness(pd.DataFrame())

    assert readiness.empty
    assert list(readiness.columns) == list(STRUCTURE_READINESS_COLUMNS)


def test_build_structure_model_plan_explodes_candidates_by_side() -> None:
    model_plan = build_structure_model_plan(_candidate_shortlist())

    assert list(model_plan.columns) == list(STRUCTURE_MODEL_PLAN_COLUMNS)
    assert model_plan["model_id"].tolist() == [
        "candidate:paired:ls",
        "candidate:paired:viral",
        "candidate:beta:ls",
        "candidate:beta:viral",
    ]

    paired_ls = model_plan.iloc[0]
    assert paired_ls["target_context"] == "ls"
    assert paired_ls["target_label"] == "RNF43-3"
    assert paired_ls["peptide"] == "TQLARFFPI"
    assert paired_ls["cdr3a"] == "CATDANMYSGGGADGLTF"
    assert paired_ls["trav"] == "TRAV17"
    assert paired_ls["has_paired_cdr3"]
    assert paired_ls["has_tcr_gene_calls"]
    assert paired_ls["has_pmhc_names"]
    assert not paired_ls["tcr_pmhc_model_ready"]
    assert paired_ls["missing_inputs"] == (
        "LS full alpha/beta variable-domain sequences; "
        "HLA protein sequence; "
        "beta-2-microglobulin sequence"
    )

    paired_viral = model_plan.iloc[1]
    assert paired_viral["target_context"] == "viral"
    assert paired_viral["target_label"] == "YFV"
    assert paired_viral["peptide"] == "LLWNGPMAV"
    assert paired_viral["cdr3a"] == "CAVNDDKIIF"
    assert paired_viral["has_paired_cdr3"]
    assert paired_viral["has_tcr_gene_calls"]

    beta_viral = model_plan.iloc[3]
    assert beta_viral["target_context"] == "viral"
    assert not beta_viral["same_hla"]
    assert not beta_viral["has_paired_cdr3"]
    assert not beta_viral["has_tcr_gene_calls"]
    assert "viral paired CDR3-alpha/beta" in beta_viral["missing_inputs"]


def test_build_structure_model_plan_returns_empty_schema_without_candidates() -> None:
    model_plan = build_structure_model_plan(pd.DataFrame())

    assert model_plan.empty
    assert list(model_plan.columns) == list(STRUCTURE_MODEL_PLAN_COLUMNS)


def test_build_structure_sequence_requirements_summarizes_sequence_inputs() -> None:
    model_plan = build_structure_model_plan(_candidate_shortlist())
    requirements = build_structure_sequence_requirements(model_plan)

    assert list(requirements.columns) == list(STRUCTURE_SEQUENCE_REQUIREMENT_COLUMNS)
    assert len(requirements) == 16
    assert requirements["sequence_target_id"].nunique() == 6

    alpha = requirements.iloc[0]
    assert alpha["requirement_id"] == "candidate:paired:ls:tcr_alpha_variable"
    assert alpha["sequence_target_id"].startswith("structure_sequence:")
    assert alpha["sequence_role"] == "tcr_alpha_variable"
    assert alpha["sequence_name"] == "RNF43-3 TCR alpha variable domain"
    assert alpha["cdr3"] == "CATDANMYSGGGADGLTF"
    assert alpha["v_gene"] == "TRAV17"
    assert alpha["j_gene"] == "TRAJ45"
    assert alpha["has_lookup_fields"]
    assert alpha["missing_lookup_fields"] == ""

    hla = requirements.iloc[2]
    assert hla["sequence_role"] == "hla_class_i_heavy_chain"
    assert hla["sequence_name"] == "HLA-A*02:01"
    assert hla["hla"] == "HLA-A*02:01"
    assert hla["has_lookup_fields"]

    missing_alpha = requirements.loc[
        requirements["requirement_id"].eq("candidate:beta:viral:tcr_alpha_variable")
    ].iloc[0]
    assert not missing_alpha["has_lookup_fields"]
    assert missing_alpha["missing_lookup_fields"] == "CDR3; V gene; J gene"
    assert missing_alpha["sequence_target_id"] not in set(
        requirements.loc[
            requirements["sequence_role"].eq("tcr_alpha_variable")
            & requirements["has_lookup_fields"],
            "sequence_target_id",
        ]
    )

    paired_beta_targets = requirements.loc[
        requirements["requirement_id"].isin(
            {
                "candidate:paired:ls:tcr_beta_variable",
                "candidate:paired:viral:tcr_beta_variable",
            }
        ),
        "sequence_target_id",
    ]
    assert paired_beta_targets.nunique() == 1


def test_build_structure_sequence_requirements_returns_empty_schema_without_rows() -> None:
    requirements = build_structure_sequence_requirements(pd.DataFrame())

    assert requirements.empty
    assert list(requirements.columns) == list(STRUCTURE_SEQUENCE_REQUIREMENT_COLUMNS)


def test_build_structure_sequence_targets_deduplicates_fillable_targets() -> None:
    requirements = build_structure_sequence_requirements(
        build_structure_model_plan(_candidate_shortlist())
    )

    targets = build_structure_sequence_targets(requirements)

    assert list(targets.columns) == list(STRUCTURE_SEQUENCE_TARGET_COLUMNS)
    assert len(targets) == 6

    beta = targets.loc[
        targets["sequence_name"].eq("TRBV9/TRBJ2-7 CASSVAAGSSYEQYF")
    ].iloc[0]
    assert beta["sequence_role"] == "tcr_beta_variable"
    assert beta["model_count"] == 4
    assert beta["candidate_count"] == 2
    assert beta["max_triage_score"] == 12
    assert beta["target_contexts"] == "ls; viral"
    assert beta["has_lookup_fields"]

    b2m = targets.loc[targets["sequence_role"].eq("beta_2_microglobulin")].iloc[0]
    assert b2m["sequence_name"] == "B2M"
    assert b2m["model_count"] == 4
    assert b2m["candidate_count"] == 2

    missing_alpha = targets.loc[targets["missing_lookup_fields"].ne("")].iloc[0]
    assert missing_alpha["sequence_name"] == "YFV TCR alpha variable domain"
    assert missing_alpha["model_count"] == 1
    assert missing_alpha["missing_lookup_fields"] == "CDR3; V gene; J gene"


def test_build_structure_sequence_targets_returns_empty_schema_without_rows() -> None:
    targets = build_structure_sequence_targets(pd.DataFrame())

    assert targets.empty
    assert list(targets.columns) == list(STRUCTURE_SEQUENCE_TARGET_COLUMNS)


def test_build_structure_sequence_target_summary_counts_fill_status() -> None:
    targets = build_structure_sequence_targets(
        build_structure_sequence_requirements(
            build_structure_model_plan(_candidate_shortlist())
        )
    )

    summary = build_structure_sequence_target_summary(targets)

    assert list(summary.columns) == list(STRUCTURE_SEQUENCE_TARGET_SUMMARY_COLUMNS)
    assert summary["sequence_role"].tolist() == [
        "tcr_alpha_variable",
        "tcr_beta_variable",
        "hla_class_i_heavy_chain",
        "beta_2_microglobulin",
    ]

    alpha = summary.iloc[0]
    assert alpha["sequence_target_count"] == 3
    assert alpha["requirement_count"] == 4
    assert alpha["fillable_target_count"] == 2
    assert alpha["blocked_target_count"] == 1
    assert alpha["filled_sequence_count"] == 0
    assert alpha["unfilled_sequence_count"] == 3
    assert alpha["top_model_count"] == 2
    assert alpha["max_triage_score"] == 12

    beta = summary.iloc[1]
    assert beta["sequence_target_count"] == 1
    assert beta["requirement_count"] == 4


def test_build_structure_sequence_target_summary_counts_filled_template() -> None:
    targets = build_structure_sequence_targets(
        build_structure_sequence_requirements(
            build_structure_model_plan(_candidate_shortlist())
        )
    )
    template = build_structure_sequence_fill_template(
        targets,
        pd.DataFrame(
            [_sequence_source(sequence_role="beta_2_microglobulin")],
            columns=STRUCTURE_SEQUENCE_SOURCE_COLUMNS,
        ),
    )

    summary = build_structure_sequence_target_summary(template)

    b2m = summary.loc[
        summary["sequence_role"].eq("beta_2_microglobulin")
    ].iloc[0]
    assert b2m["sequence_target_count"] == 1
    assert b2m["filled_sequence_count"] == 1
    assert b2m["unfilled_sequence_count"] == 0


def test_build_structure_sequence_target_summary_returns_empty_schema_without_rows() -> None:
    summary = build_structure_sequence_target_summary(pd.DataFrame())

    assert summary.empty
    assert list(summary.columns) == list(STRUCTURE_SEQUENCE_TARGET_SUMMARY_COLUMNS)


def test_build_structure_sequence_fill_template_prepares_curation_rows() -> None:
    targets = build_structure_sequence_targets(
        build_structure_sequence_requirements(
            build_structure_model_plan(_candidate_shortlist())
        )
    )
    targets.loc[
        targets["sequence_role"].eq("beta_2_microglobulin"),
        "sequence",
    ] = "B2MSEQ"

    template = build_structure_sequence_fill_template(targets)

    assert list(template.columns) == list(STRUCTURE_SEQUENCE_FILL_TEMPLATE_COLUMNS)
    assert len(template) == 6
    assert template["fill_status"].value_counts().to_dict() == {
        "needs_sequence": 4,
        "filled": 1,
        "blocked_lookup_fields": 1,
    }

    missing_alpha = template.iloc[-1]
    assert missing_alpha["fill_status"] == "blocked_lookup_fields"
    assert missing_alpha["missing_lookup_fields"] == "CDR3; V gene; J gene"
    assert missing_alpha["sequence_source"] == ""
    assert missing_alpha["sequence_accession"] == ""
    assert missing_alpha["curator_notes"] == ""


def test_build_structure_sequence_fill_template_merges_sequence_sources() -> None:
    targets = build_structure_sequence_targets(
        build_structure_sequence_requirements(
            build_structure_model_plan(_candidate_shortlist())
        )
    )

    template = build_structure_sequence_fill_template(
        targets,
        pd.DataFrame(
            [
                _sequence_source(
                    sequence_role="beta_2_microglobulin",
                    sequence_name="B2M",
                    sequence="B2MSEQ",
                    sequence_accession="UniProt:P61769",
                )
            ],
            columns=STRUCTURE_SEQUENCE_SOURCE_COLUMNS,
        ),
    )

    b2m = template.loc[template["sequence_role"].eq("beta_2_microglobulin")].iloc[0]
    assert b2m["fill_status"] == "filled"
    assert b2m["sequence"] == "B2MSEQ"
    assert b2m["sequence_source"] == "UniProt"
    assert b2m["sequence_accession"] == "UniProt:P61769"


def test_build_structure_sequence_fill_template_rejects_duplicate_sources() -> None:
    targets = build_structure_sequence_targets(
        build_structure_sequence_requirements(
            build_structure_model_plan(_candidate_shortlist())
        )
    )
    sources = pd.DataFrame(
        [
            _sequence_source(sequence_role="beta_2_microglobulin"),
            _sequence_source(sequence_role="beta_2_microglobulin"),
        ],
        columns=STRUCTURE_SEQUENCE_SOURCE_COLUMNS,
    )

    with pytest.raises(ValueError, match="Duplicate sequence source target"):
        build_structure_sequence_fill_template(targets, sources)


def test_build_structure_sequence_fill_template_returns_empty_schema_without_rows() -> None:
    template = build_structure_sequence_fill_template(pd.DataFrame())

    assert template.empty
    assert list(template.columns) == list(STRUCTURE_SEQUENCE_FILL_TEMPLATE_COLUMNS)


def test_build_tcr_germline_targets_deduplicates_missing_vj_genes() -> None:
    requirements = build_structure_sequence_requirements(
        build_structure_model_plan(_candidate_shortlist())
    )
    template = build_structure_sequence_fill_template(
        build_structure_sequence_targets(requirements)
    )

    targets = build_tcr_germline_targets(template, requirements)

    assert list(targets.columns) == list(TCR_GERMLINE_TARGET_COLUMNS)
    assert len(targets) == 6
    assert set(targets["gene"]) == {
        "TRAV12-2",
        "TRAJ30",
        "TRAV17",
        "TRAJ45",
        "TRBV9",
        "TRBJ2-7",
    }

    trbv = targets.loc[targets["gene"].eq("TRBV9")].iloc[0]
    assert trbv["segment_target_id"].startswith("tcr_germline:")
    assert trbv["chain"] == "beta"
    assert trbv["segment_role"] == "trbv"
    assert trbv["target_count"] == 1
    assert trbv["model_count"] == 4
    assert trbv["candidate_count"] == 2
    assert trbv["max_triage_score"] == 12
    assert trbv["sequence"] == ""
    assert trbv["sequence_source"] == ""
    assert trbv["curator_notes"] == ""


def test_build_tcr_germline_targets_merges_germline_sources() -> None:
    requirements = build_structure_sequence_requirements(
        build_structure_model_plan(_candidate_shortlist())
    )
    template = build_structure_sequence_fill_template(
        build_structure_sequence_targets(requirements)
    )

    targets = build_tcr_germline_targets(
        template,
        requirements,
        pd.DataFrame(
            [
                _germline_source(
                    chain="beta",
                    segment_role="trbv",
                    gene="TRBV9",
                    allele="TRBV9*01",
                    sequence="TRBVSEQ",
                )
            ],
            columns=TCR_GERMLINE_SOURCE_COLUMNS,
        ),
    )

    trbv = targets.loc[targets["gene"].eq("TRBV9")].iloc[0]
    assert trbv["sequence"] == "TRBVSEQ"
    assert trbv["sequence_source"] == "IMGT/GENE-DB"
    assert trbv["sequence_accession"] == "IMGT:TRBV9*01"


def test_build_tcr_germline_targets_rejects_duplicate_germline_sources() -> None:
    requirements = build_structure_sequence_requirements(
        build_structure_model_plan(_candidate_shortlist())
    )
    template = build_structure_sequence_fill_template(
        build_structure_sequence_targets(requirements)
    )
    sources = pd.DataFrame(
        [
            _germline_source(chain="beta", segment_role="trbv", gene="TRBV9"),
            _germline_source(chain="beta", segment_role="trbv", gene="TRBV9"),
        ],
        columns=TCR_GERMLINE_SOURCE_COLUMNS,
    )

    with pytest.raises(ValueError, match="Duplicate TCR germline source"):
        build_tcr_germline_targets(template, requirements, sources)


def test_build_tcr_germline_targets_returns_empty_schema_without_rows() -> None:
    targets = build_tcr_germline_targets(pd.DataFrame(), pd.DataFrame())

    assert targets.empty
    assert list(targets.columns) == list(TCR_GERMLINE_TARGET_COLUMNS)


def test_build_tcr_variable_sequence_sources_assembles_variable_domains() -> None:
    targets = build_structure_sequence_targets(
        build_structure_sequence_requirements(
            build_structure_model_plan(_candidate_shortlist())
        )
    )

    sources = build_tcr_variable_sequence_sources(
        targets,
        _germline_sources(),
    )

    assert list(sources.columns) == list(STRUCTURE_SEQUENCE_SOURCE_COLUMNS)
    assert len(sources) == 3

    alpha = sources.loc[
        sources["sequence_name"].eq("TRAV17/TRAJ45 CATDANMYSGGGADGLTF")
    ].iloc[0]
    assert alpha["sequence_role"] == "tcr_alpha_variable"
    assert alpha["cdr3"] == "CATDANMYSGGGADGLTF"
    assert alpha["sequence"] == "TRAV17CATDANMYSGGGADGLTFTRAJ45"
    assert alpha["sequence_accession"] == "IMGT:TRAV17*01; IMGT:TRAJ45*01"

    beta = sources.loc[
        sources["sequence_name"].eq("TRBV9/TRBJ2-7 CASSVAAGSSYEQYF")
    ].iloc[0]
    assert beta["sequence_role"] == "tcr_beta_variable"
    assert beta["sequence"] == "TRBV9CASSVAAGSSYEQYFTRBJ27"


def test_build_tcr_variable_sequence_sources_rejects_missing_segments() -> None:
    targets = build_structure_sequence_targets(
        build_structure_sequence_requirements(
            build_structure_model_plan(_candidate_shortlist())
        )
    )

    with pytest.raises(ValueError, match="Missing TCR germline segment source"):
        build_tcr_variable_sequence_sources(
            targets,
            pd.DataFrame(
                [
                    _germline_source(
                        chain="alpha",
                        segment_role="trav",
                        gene="TRAV17",
                    )
                ],
                columns=TCR_GERMLINE_SOURCE_COLUMNS,
            ),
        )


def test_build_tcr_variable_sequence_sources_returns_empty_schema_without_rows() -> None:
    sources = build_tcr_variable_sequence_sources(pd.DataFrame(), pd.DataFrame())

    assert sources.empty
    assert list(sources.columns) == list(STRUCTURE_SEQUENCE_SOURCE_COLUMNS)


def test_build_structure_model_inputs_builds_ready_package_manifest() -> None:
    model_inputs = build_structure_model_inputs(*_structure_model_input_parts())

    assert list(model_inputs.columns) == list(STRUCTURE_MODEL_INPUT_COLUMNS)
    assert len(model_inputs) == 4
    assert model_inputs["model_input_status"].value_counts().to_dict() == {
        "ready": 3,
        "missing_inputs": 1,
    }

    paired_ls = model_inputs.loc[
        model_inputs["model_id"].eq("candidate:paired:ls")
    ].iloc[0]
    assert paired_ls["model_input_id"] == "candidate_paired_ls"
    assert paired_ls["alphafold3_json"] == "alphafold3/candidate_paired_ls.json"
    assert paired_ls["multichain_fasta"] == "fasta/candidate_paired_ls.fasta"
    assert paired_ls["tcr_alpha_variable_sequence"] == "TRAV17CATDANMYSGGGADGLTFTRAJ45"
    assert paired_ls["tcr_beta_variable_sequence"] == "TRBV9CASSVAAGSSYEQYFTRBJ27"
    assert paired_ls["hla_sequence"] == "HLASEQ"
    assert paired_ls["b2m_sequence"] == "B2MSEQ"

    missing_viral = model_inputs.loc[
        model_inputs["model_id"].eq("candidate:beta:viral")
    ].iloc[0]
    assert missing_viral["model_input_status"] == "missing_inputs"
    assert missing_viral["missing_inputs"] == "TCR alpha variable domain"
    assert missing_viral["alphafold3_json"] == ""


def test_alphafold3_model_input_builds_chain_json() -> None:
    model_inputs = build_structure_model_inputs(*_structure_model_input_parts())
    row = model_inputs.loc[
        model_inputs["model_id"].eq("candidate:paired:ls")
    ].iloc[0]

    payload = alphafold3_model_input(row)

    assert payload["name"] == "candidate_paired_ls"
    assert payload["dialect"] == "alphafold3"
    assert payload["version"] == 1
    assert [item["protein"]["id"] for item in payload["sequences"]] == [
        "A",
        "B",
        "C",
        "D",
        "E",
    ]
    assert payload["sequences"][2]["protein"]["sequence"] == "TQLARFFPI"


def test_boltz_structure_payload_builds_entities() -> None:
    model_inputs = build_structure_model_inputs(*_structure_model_input_parts())
    row = model_inputs.loc[
        model_inputs["model_id"].eq("candidate:paired:ls")
    ].iloc[0]

    payload = boltz_structure_payload(row)

    assert [entity["type"] for entity in payload["entities"]] == ["protein"] * 5
    assert [entity["chain_ids"] for entity in payload["entities"]] == [
        ["A"],
        ["B"],
        ["C"],
        ["D"],
        ["E"],
    ]
    assert payload["entities"][0]["value"] == "HLASEQ"
    assert payload["entities"][2]["value"] == "TQLARFFPI"


def test_multichain_fasta_model_input_builds_chain_fasta() -> None:
    model_inputs = build_structure_model_inputs(*_structure_model_input_parts())
    row = model_inputs.loc[
        model_inputs["model_id"].eq("candidate:paired:viral")
    ].iloc[0]

    fasta = multichain_fasta_model_input(row)

    assert fasta.startswith(">A|protein|hla_class_i_heavy_chain\nHLASEQ\n")
    assert ">C|protein|peptide\nLLWNGPMAV\n" in fasta
    assert fasta.endswith(">E|protein|tcr_beta_variable\nTRBV9CASSVAAGSSYEQYFTRBJ27\n")


def test_build_boltz_structure_batch_selects_first_batch_rows() -> None:
    model_inputs = build_structure_model_inputs(*_structure_model_input_parts())
    top_ready_model_inputs = pd.DataFrame(
        [
            _top_ready_model_input("candidate_paired_viral", selection_rank=1),
            _top_ready_model_input("candidate_paired_ls", selection_rank=1),
            _top_ready_model_input("candidate_beta_ls", selection_rank=2),
        ]
    )

    batch = build_boltz_structure_batch(top_ready_model_inputs, model_inputs)

    assert list(batch.columns) == list(BOLTZ_STRUCTURE_BATCH_COLUMNS)
    assert batch["model_input_id"].tolist() == [
        "candidate_paired_ls",
        "candidate_paired_viral",
        "candidate_beta_ls",
    ]
    assert batch["boltz_run_name"].tolist() == [
        "first_boltz_af3_smoke__candidate_paired_ls",
        "first_boltz_af3_smoke__candidate_paired_viral",
        "first_boltz_af3_smoke__candidate_beta_ls",
    ]
    assert batch["boltz_json"].tolist() == [
        "boltz/candidate_paired_ls.json",
        "boltz/candidate_paired_viral.json",
        "boltz/candidate_beta_ls.json",
    ]


def test_build_deng_priority_boltz_batch_selects_ready_unmodeled_pairs() -> None:
    batch = build_deng_priority_boltz_batch(
        _deng_priority_queue(),
        _deng_priority_ready_model_inputs(),
        _deng_priority_model_inputs(),
        max_non_cmv=1,
        max_public_cmv=1,
    )

    assert list(batch.columns) == list(DENG_PRIORITY_BOLTZ_BATCH_COLUMNS)
    assert batch["model_input_id"].tolist() == [
        "clean_ls",
        "clean_viral",
        "cmv_ls",
        "cmv_viral",
    ]
    assert batch["selection_rank"].tolist() == [1, 1, 2, 2]
    assert batch["structure_priority_rank"].tolist() == [1, 1, 2, 2]
    assert batch["boltz_run_name"].tolist() == [
        "deng_priority_boltz__clean_ls",
        "deng_priority_boltz__clean_viral",
        "deng_priority_boltz__cmv_ls",
        "deng_priority_boltz__cmv_viral",
    ]
    assert batch["boltz_json"].tolist() == [
        "boltz_deng_priority/clean_ls.json",
        "boltz_deng_priority/clean_viral.json",
        "boltz_deng_priority/cmv_ls.json",
        "boltz_deng_priority/cmv_viral.json",
    ]


def test_build_deng_priority_boltz_decoy_pairs_collapses_native_batch() -> None:
    batch = build_deng_priority_boltz_batch(
        _deng_priority_queue(),
        _deng_priority_ready_model_inputs(),
        _deng_priority_model_inputs(),
        max_non_cmv=1,
        max_public_cmv=1,
    )

    pairs = build_deng_priority_boltz_decoy_pairs(batch)

    assert list(pairs.columns) == list(DENG_PRIORITY_BOLTZ_DECOY_PAIR_COLUMNS)
    assert pairs["candidate_id"].tolist() == ["candidate:clean", "candidate:cmv"]
    assert pairs["selection_rank"].tolist() == [1, 2]
    assert pairs["ls_model_input_id"].tolist() == ["clean_ls", "cmv_ls"]
    assert pairs["viral_model_input_id"].tolist() == ["clean_viral", "cmv_viral"]


def test_build_deng_priority_boltz_run_summary_keeps_priority_metadata(
    tmp_path: Path,
) -> None:
    batch = build_deng_priority_boltz_batch(
        _deng_priority_queue(),
        _deng_priority_ready_model_inputs(),
        _deng_priority_model_inputs(),
        max_non_cmv=1,
        max_public_cmv=1,
    )
    _write_boltz_run(tmp_path, batch.iloc[0]["boltz_run_name"])

    summary = build_deng_priority_boltz_run_summary(batch, tmp_path)

    assert list(summary.columns) == list(DENG_PRIORITY_BOLTZ_RUN_SUMMARY_COLUMNS)
    assert summary["model_input_id"].tolist() == [
        "clean_ls",
        "clean_viral",
        "cmv_ls",
        "cmv_viral",
    ]
    assert summary["structure_priority_rank"].tolist() == [1, 1, 2, 2]
    assert summary["priority_tier"].tolist() == [
        "ready_non_cmv",
        "ready_non_cmv",
        "ready_public_cmv",
        "ready_public_cmv",
    ]

    completed = summary.iloc[0]
    assert completed["priority_reason"] == "clean"
    assert completed["sample_count"] == 3
    assert completed["hla_compatible_match_rows"] == 5
    assert completed["beta_group_id"] == "group-a"
    assert completed["download_status"] == "downloaded"
    assert completed["iptm"] == 0.94

    missing = summary.iloc[1]
    assert missing["download_status"] == "missing_run_dir"


def test_build_boltz_cross_dock_batch_swaps_tcrs_and_pmhcs() -> None:
    model_inputs = build_structure_model_inputs(*_structure_model_input_parts())
    native_batch = build_boltz_structure_batch(
        pd.DataFrame(
            [
                _top_ready_model_input("candidate_paired_viral", selection_rank=1),
                _top_ready_model_input("candidate_paired_ls", selection_rank=1),
            ]
        ),
        model_inputs,
    )

    cross_dock = build_boltz_cross_dock_batch(native_batch, model_inputs)

    assert list(cross_dock.columns) == list(BOLTZ_CROSS_DOCK_BATCH_COLUMNS)
    assert cross_dock["target_context"].tolist() == [
        "ls_tcr_on_viral_pmhc",
        "viral_tcr_on_ls_pmhc",
    ]
    assert cross_dock["model_input_id"].tolist() == [
        "candidate_paired_ls_tcr_on_viral_pmhc",
        "candidate_paired_viral_tcr_on_ls_pmhc",
    ]
    assert cross_dock["source_tcr_model_input_id"].tolist() == [
        "candidate_paired_ls",
        "candidate_paired_viral",
    ]
    assert cross_dock["target_pmhc_model_input_id"].tolist() == [
        "candidate_paired_viral",
        "candidate_paired_ls",
    ]

    ls_on_viral = cross_dock.iloc[0]
    assert ls_on_viral["target_label"] == "RNF43-3 TCR on YFV pMHC"
    assert ls_on_viral["peptide"] == "LLWNGPMAV"
    assert ls_on_viral["cdr3a"] == "CATDANMYSGGGADGLTF"
    assert ls_on_viral["cdr3b"] == "CASSVAAGSSYEQYF"
    assert ls_on_viral["boltz_json"] == (
        "boltz_cross_dock/candidate_paired_ls_tcr_on_viral_pmhc.json"
    )


def test_build_boltz_cross_dock_batch_accepts_custom_json_directory() -> None:
    model_inputs = build_structure_model_inputs(*_structure_model_input_parts())
    native_batch = build_boltz_structure_batch(
        pd.DataFrame(
            [
                _top_ready_model_input("candidate_paired_ls", selection_rank=1),
                _top_ready_model_input("candidate_paired_viral", selection_rank=1),
            ]
        ),
        model_inputs,
    )

    cross_dock = build_boltz_cross_dock_batch(
        native_batch,
        model_inputs,
        batch_name="deng_boltz_cross_dock",
        boltz_json_dir="boltz_deng_cross_dock",
    )

    assert cross_dock["batch_name"].unique().tolist() == ["deng_boltz_cross_dock"]
    assert cross_dock["boltz_run_name"].tolist() == [
        "deng_boltz_cross_dock__candidate_paired_ls_tcr_on_viral_pmhc",
        "deng_boltz_cross_dock__candidate_paired_viral_tcr_on_ls_pmhc",
    ]
    assert cross_dock["boltz_json"].tolist() == [
        "boltz_deng_cross_dock/candidate_paired_ls_tcr_on_viral_pmhc.json",
        "boltz_deng_cross_dock/candidate_paired_viral_tcr_on_ls_pmhc.json",
    ]


def test_build_boltz_decoy_batch_selects_same_hla_wrong_peptides() -> None:
    batch = build_boltz_decoy_batch(
        _decoy_ready_pairs(),
        _decoy_model_inputs(),
        max_decoys_per_source=2,
    )

    assert list(batch.columns) == list(BOLTZ_DECOY_BATCH_COLUMNS)
    assert batch["decoy_kind"].tolist() == [
        "ls_tcr_on_decoy_viral_pmhc",
        "ls_tcr_on_decoy_viral_pmhc",
        "viral_tcr_on_decoy_ls_pmhc",
    ]
    assert batch["decoy_rank"].tolist() == [1, 2, 1]
    assert batch["source_tcr_model_input_id"].tolist() == [
        "source_ls",
        "source_ls",
        "source_viral",
    ]
    assert batch["target_pmhc_model_input_id"].tolist() == [
        "other_viral",
        "third_viral",
        "other_ls",
    ]
    assert batch["peptide"].tolist() == [
        "BBBBBBBBB",
        "CCCCCCCCC",
        "EEEEEEEEE",
    ]
    assert batch["hla"].unique().tolist() == ["HLA-A*02:01"]
    assert batch["boltz_json"].str.startswith("boltz_decoys/").all()


def test_build_boltz_decoy_batch_accepts_custom_json_dir() -> None:
    batch = build_boltz_decoy_batch(
        _decoy_ready_pairs(),
        _decoy_model_inputs(),
        max_decoys_per_source=2,
        batch_name="deng_boltz_decoy",
        boltz_json_dir="boltz_deng_decoy",
    )

    assert batch["batch_name"].unique().tolist() == ["deng_boltz_decoy"]
    assert batch["boltz_json"].str.startswith("boltz_deng_decoy/").all()


def test_build_boltz_decoy_submit_batch_prioritizes_first_decoys() -> None:
    decoys = build_boltz_decoy_batch(
        _decoy_ready_pairs(),
        _decoy_model_inputs(),
        max_decoys_per_source=2,
    )

    submit_batch = build_boltz_decoy_submit_batch(decoys)

    assert list(submit_batch.columns) == list(BOLTZ_DECOY_SUBMIT_BATCH_COLUMNS)
    assert submit_batch["submit_rank"].tolist() == [1, 2, 3]
    assert submit_batch["decoy_rank"].tolist() == [1, 1, 2]
    assert submit_batch["source_tcr_model_input_id"].tolist() == [
        "source_ls",
        "source_viral",
        "source_ls",
    ]


def test_build_boltz_decoy_submit_batch_limits_rows() -> None:
    decoys = build_boltz_decoy_batch(
        _decoy_ready_pairs(),
        _decoy_model_inputs(),
        max_decoys_per_source=2,
    )

    submit_batch = build_boltz_decoy_submit_batch(decoys, max_rows=2)

    assert submit_batch["submit_rank"].tolist() == [1, 2]
    assert submit_batch["source_tcr_context"].tolist() == ["ls", "viral"]


def test_build_boltz_decoy_submit_batch_returns_empty_schema_without_rows() -> None:
    submit_batch = build_boltz_decoy_submit_batch(pd.DataFrame())

    assert submit_batch.empty
    assert list(submit_batch.columns) == list(BOLTZ_DECOY_SUBMIT_BATCH_COLUMNS)


def test_build_boltz_decoy_submit_batch_rejects_invalid_limits() -> None:
    with pytest.raises(ValueError, match="max_rows"):
        build_boltz_decoy_submit_batch(
            build_boltz_decoy_batch(_decoy_ready_pairs(), _decoy_model_inputs()),
            max_rows=0,
        )


def test_build_boltz_decoy_batch_returns_empty_schema_without_rows() -> None:
    batch = build_boltz_decoy_batch(pd.DataFrame(), pd.DataFrame())

    assert batch.empty
    assert list(batch.columns) == list(BOLTZ_DECOY_BATCH_COLUMNS)


def test_build_boltz_decoy_batch_rejects_invalid_limits() -> None:
    with pytest.raises(ValueError, match="max_decoys_per_source"):
        build_boltz_decoy_batch(
            _decoy_ready_pairs(),
            _decoy_model_inputs(),
            max_decoys_per_source=0,
        )


def test_build_deng_priority_boltz_batch_rejects_invalid_limits() -> None:
    with pytest.raises(ValueError, match="max_non_cmv"):
        build_deng_priority_boltz_batch(
            pd.DataFrame(),
            pd.DataFrame(),
            pd.DataFrame(),
            max_non_cmv=-1,
        )

    with pytest.raises(ValueError, match="max_public_cmv"):
        build_deng_priority_boltz_batch(
            pd.DataFrame(),
            pd.DataFrame(),
            pd.DataFrame(),
            max_public_cmv=-1,
        )


def test_build_deng_priority_boltz_run_summary_returns_empty_schema_without_rows(
    tmp_path: Path,
) -> None:
    summary = build_deng_priority_boltz_run_summary(pd.DataFrame(), tmp_path)

    assert summary.empty
    assert list(summary.columns) == list(DENG_PRIORITY_BOLTZ_RUN_SUMMARY_COLUMNS)


def test_build_boltz_run_summary_reads_downloaded_metrics(tmp_path: Path) -> None:
    model_inputs = build_structure_model_inputs(*_structure_model_input_parts())
    batch = build_boltz_structure_batch(
        pd.DataFrame(
            [
                _top_ready_model_input("candidate_paired_viral", selection_rank=1),
                _top_ready_model_input("candidate_paired_ls", selection_rank=1),
            ]
        ),
        model_inputs,
    )
    _write_boltz_run(
        tmp_path,
        "first_boltz_af3_smoke__candidate_paired_ls",
    )

    summary = build_boltz_run_summary(batch, tmp_path)

    assert list(summary.columns) == list(BOLTZ_RUN_SUMMARY_COLUMNS)
    assert summary["model_input_id"].tolist() == [
        "candidate_paired_ls",
        "candidate_paired_viral",
    ]

    completed = summary.iloc[0]
    assert completed["download_status"] == "downloaded"
    assert completed["boltz_status"] == "succeeded"
    assert completed["job_id"] == "sab_pred_test"
    assert completed["model"] == "boltz-2.1"
    assert completed["structure_confidence"] == 0.95
    assert completed["iptm"] == 0.94
    assert completed["predicted_cif"].endswith("sab_pred_test_predicted.cif")
    assert completed["pae_npz"].endswith("sample_0_pae.npz")

    missing = summary.iloc[1]
    assert missing["download_status"] == "missing_run_dir"
    assert missing["job_id"] == ""
    assert pd.isna(missing["structure_confidence"])


def test_build_boltz_run_summary_returns_empty_schema_without_rows(
    tmp_path: Path,
) -> None:
    summary = build_boltz_run_summary(pd.DataFrame(), tmp_path)

    assert summary.empty
    assert list(summary.columns) == list(BOLTZ_RUN_SUMMARY_COLUMNS)


def test_build_boltz_decoy_run_summary_keeps_decoy_metadata(
    tmp_path: Path,
) -> None:
    decoys = build_boltz_decoy_submit_batch(
        build_boltz_decoy_batch(
            _decoy_ready_pairs(),
            _decoy_model_inputs(),
            max_decoys_per_source=2,
        )
    )
    _write_boltz_run(tmp_path, decoys.iloc[0]["boltz_run_name"])

    summary = build_boltz_decoy_run_summary(decoys, tmp_path)

    assert list(summary.columns) == list(BOLTZ_DECOY_RUN_SUMMARY_COLUMNS)
    assert summary["submit_rank"].tolist() == [1, 2, 3]

    completed = summary.iloc[0]
    assert completed["decoy_rank"] == 1
    assert completed["decoy_kind"] == "ls_tcr_on_decoy_viral_pmhc"
    assert completed["source_candidate_id"] == "candidate:source"
    assert completed["target_pmhc_candidate_id"] == "candidate:other"
    assert completed["download_status"] == "downloaded"
    assert completed["iptm"] == 0.94

    missing = summary.iloc[1]
    assert missing["download_status"] == "missing_run_dir"


def test_build_boltz_decoy_run_summary_returns_empty_schema_without_rows(
    tmp_path: Path,
) -> None:
    summary = build_boltz_decoy_run_summary(pd.DataFrame(), tmp_path)

    assert summary.empty
    assert list(summary.columns) == list(BOLTZ_DECOY_RUN_SUMMARY_COLUMNS)


def test_build_structure_model_inputs_returns_empty_schema_without_rows() -> None:
    model_inputs = build_structure_model_inputs(
        pd.DataFrame(),
        pd.DataFrame(),
        pd.DataFrame(),
    )

    assert model_inputs.empty
    assert list(model_inputs.columns) == list(STRUCTURE_MODEL_INPUT_COLUMNS)


def test_build_boltz_structure_batch_returns_empty_schema_without_rows() -> None:
    batch = build_boltz_structure_batch(pd.DataFrame(), pd.DataFrame())

    assert batch.empty
    assert list(batch.columns) == list(BOLTZ_STRUCTURE_BATCH_COLUMNS)


def test_build_boltz_cross_dock_batch_returns_empty_schema_without_rows() -> None:
    batch = build_boltz_cross_dock_batch(pd.DataFrame(), pd.DataFrame())

    assert batch.empty
    assert list(batch.columns) == list(BOLTZ_CROSS_DOCK_BATCH_COLUMNS)


def _candidate_shortlist() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _candidate(
                candidate_id="candidate:beta",
                same_hla=False,
                viral_cdr3a="",
                viral_trav="",
                viral_traj="",
                triage_score=4,
            ),
            _candidate(
                candidate_id="candidate:paired",
                same_hla=True,
                viral_cdr3a="CAVNDDKIIF",
                viral_trav="TRAV12-2",
                viral_traj="TRAJ30",
                triage_score=12,
            ),
        ]
    )


def _candidate(
    candidate_id: str,
    same_hla: bool,
    viral_cdr3a: str,
    viral_trav: str,
    viral_traj: str,
    triage_score: int,
) -> dict[str, object]:
    return {
        "candidate_id": candidate_id,
        "candidate_tier": "medium",
        "triage_score": triage_score,
        "ls_clone_id": "duzagac_2026:RNF43-3_C5",
        "ls_epitope": "RNF43-3",
        "ls_peptide": "TQLARFFPI",
        "ls_hla": "HLA-A*02:01",
        "ls_cdr3a": "CATDANMYSGGGADGLTF",
        "ls_trav": "TRAV17",
        "ls_traj": "TRAJ45",
        "ls_cdr3b": "CASSVAAGSSYEQYF",
        "ls_trbv": "TRBV9",
        "ls_trbj": "TRBJ2-7",
        "viral_antigen_species": "YFV",
        "viral_epitope": "LLWNGPMAV",
        "viral_hla": "HLA-A*02:01",
        "viral_cdr3a": viral_cdr3a,
        "viral_trav": viral_trav,
        "viral_traj": viral_traj,
        "viral_cdr3b": "CASSVAAGSSYEQYF",
        "viral_trbv": "TRBV9",
        "viral_trbj": "TRBJ2-7",
        "same_hla": same_hla,
    }


def _decoy_ready_pairs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "selection_rank": 1,
                "candidate_id": "candidate:source",
                "candidate_tier": "medium",
                "triage_score": 12,
                "ls_clone_id": "duzagac_2026:RNF43-3_C5",
                "ls_epitope": "RNF43-3",
                "viral_antigen_species": "YFV",
                "ls_model_input_id": "source_ls",
                "viral_model_input_id": "source_viral",
            }
        ]
    )


def _decoy_model_inputs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _decoy_model_input(
                "source_ls",
                "candidate:source",
                target_context="ls",
                target_label="RNF43-3",
                peptide="AAAAAAAAA",
                triage_score=12,
            ),
            _decoy_model_input(
                "source_viral",
                "candidate:source",
                target_context="viral",
                target_label="YFV",
                peptide="VVVVVVVVV",
                triage_score=12,
            ),
            _decoy_model_input(
                "other_viral",
                "candidate:other",
                target_context="viral",
                target_label="SARS-CoV-2",
                peptide="BBBBBBBBB",
                triage_score=11,
            ),
            _decoy_model_input(
                "third_viral",
                "candidate:third",
                target_context="viral",
                target_label="CMV",
                peptide="CCCCCCCCC",
                triage_score=6,
            ),
            _decoy_model_input(
                "true_peptide_viral",
                "candidate:true-peptide",
                target_context="viral",
                target_label="YFV",
                peptide="VVVVVVVVV",
                triage_score=99,
            ),
            _decoy_model_input(
                "wrong_hla_viral",
                "candidate:wrong-hla",
                target_context="viral",
                target_label="EBV",
                peptide="DDDDDDDDD",
                hla="HLA-B*07:02",
                triage_score=99,
            ),
            _decoy_model_input(
                "other_ls",
                "candidate:other-ls",
                target_context="ls",
                target_label="MSH3",
                peptide="EEEEEEEEE",
                triage_score=5,
            ),
        ]
    )


def _decoy_model_input(
    model_input_id: str,
    candidate_id: str,
    target_context: str,
    target_label: str,
    peptide: str,
    triage_score: int,
    hla: str = "HLA-A*02:01",
) -> dict[str, object]:
    return {
        "model_input_id": model_input_id,
        "candidate_id": candidate_id,
        "target_context": target_context,
        "candidate_tier": "medium",
        "triage_score": triage_score,
        "target_label": target_label,
        "peptide": peptide,
        "hla": hla,
        "cdr3a": f"CAV{model_input_id}",
        "trav": "TRAV17",
        "traj": "TRAJ45",
        "cdr3b": f"CAS{model_input_id}",
        "trbv": "TRBV9",
        "trbj": "TRBJ2-7",
        "model_input_status": "ready",
        "tcr_alpha_variable_sequence": f"AAAA{model_input_id}",
        "tcr_beta_variable_sequence": f"BBBB{model_input_id}",
        "hla_sequence": f"HHHH{hla}",
        "b2m_sequence": "B2MSEQ",
    }


def _sequence_source(
    sequence_role: str,
    sequence_name: str = "",
    cdr3: str = "",
    v_gene: str = "",
    j_gene: str = "",
    hla: str = "",
    sequence: str = "SEQUENCE",
    sequence_accession: str = "source:accession",
) -> dict[str, object]:
    return {
        "sequence_role": sequence_role,
        "sequence_name": sequence_name,
        "cdr3": cdr3,
        "v_gene": v_gene,
        "j_gene": j_gene,
        "hla": hla,
        "sequence": sequence,
        "sequence_source": "UniProt",
        "sequence_accession": sequence_accession,
        "sequence_url": "https://example.com/sequence",
        "curator_notes": "test sequence source",
    }


def _germline_source(
    chain: str,
    segment_role: str,
    gene: str,
    allele: str = "TRBV9*01",
    sequence: str = "SEQUENCE",
) -> dict[str, object]:
    return {
        "chain": chain,
        "segment_role": segment_role,
        "gene": gene,
        "allele": allele,
        "sequence": sequence,
        "sequence_source": "IMGT/GENE-DB",
        "sequence_accession": f"IMGT:{allele}",
        "sequence_url": "https://example.com/imgt",
        "curator_notes": "test TCR germline source",
    }


def _germline_sources() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _germline_source(
                chain="alpha",
                segment_role="trav",
                gene="TRAV17",
                allele="TRAV17*01",
                sequence="TRAV17CATD",
            ),
            _germline_source(
                chain="alpha",
                segment_role="traj",
                gene="TRAJ45",
                allele="TRAJ45*01",
                sequence="YSGGGADGLTFTRAJ45",
            ),
            _germline_source(
                chain="alpha",
                segment_role="trav",
                gene="TRAV12-2",
                allele="TRAV12-2*01",
                sequence="TRAV122CAVN",
            ),
            _germline_source(
                chain="alpha",
                segment_role="traj",
                gene="TRAJ30",
                allele="TRAJ30*01",
                sequence="RDDKIIFTRAJ30",
            ),
            _germline_source(
                chain="beta",
                segment_role="trbv",
                gene="TRBV9",
                allele="TRBV9*01",
                sequence="TRBV9CASSV",
            ),
            _germline_source(
                chain="beta",
                segment_role="trbj",
                gene="TRBJ2-7",
                allele="TRBJ2-7*01",
                sequence="SYEQYFTRBJ27",
            ),
        ],
        columns=TCR_GERMLINE_SOURCE_COLUMNS,
    )


def _structure_model_input_parts() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    model_plan = build_structure_model_plan(_candidate_shortlist())
    requirements = build_structure_sequence_requirements(model_plan)
    targets = build_structure_sequence_targets(requirements)
    tcr_sources = build_tcr_variable_sequence_sources(targets, _germline_sources())
    other_sources = pd.DataFrame(
        [
            _sequence_source(
                sequence_role="hla_class_i_heavy_chain",
                sequence_name="HLA-A*02:01",
                hla="HLA-A*02:01",
                sequence="HLASEQ",
            ),
            _sequence_source(
                sequence_role="beta_2_microglobulin",
                sequence_name="B2M",
                sequence="B2MSEQ",
            ),
        ],
        columns=STRUCTURE_SEQUENCE_SOURCE_COLUMNS,
    )
    filled = build_structure_sequence_fill_template(
        targets,
        pd.concat([tcr_sources, other_sources], ignore_index=True),
    )
    return model_plan, requirements, filled


def _top_ready_model_input(
    model_input_id: str,
    selection_rank: int,
    batch_name: str = "first_boltz_af3_smoke",
) -> dict[str, object]:
    return {
        "model_input_id": model_input_id,
        "selection_rank": selection_rank,
        "batch_name": batch_name,
    }


def _deng_priority_queue() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "candidate_id": ["candidate:clean", "candidate:cmv", "candidate:old"],
            "structure_priority_rank": [1, 2, 3],
            "priority_tier": [
                "ready_non_cmv",
                "ready_public_cmv",
                "already_modeled",
            ],
            "ready_for_new_boltz": [True, True, False],
            "structure_priority_score": [10.0, 7.0, 4.0],
            "priority_reason": ["clean", "cmv", "old"],
            "sample_count": [3, 2, 1],
            "hla_compatible_match_rows": [5, 4, 2],
            "beta_group_id": ["group-a", "group-b", "group-c"],
        }
    )


def _deng_priority_ready_model_inputs() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "candidate_id": [
                "candidate:clean",
                "candidate:clean",
                "candidate:cmv",
                "candidate:cmv",
                "candidate:old",
                "candidate:old",
            ],
            "model_input_id": [
                "clean_ls",
                "clean_viral",
                "cmv_ls",
                "cmv_viral",
                "old_ls",
                "old_viral",
            ],
            "target_context": ["ls", "viral", "ls", "viral", "ls", "viral"],
        }
    )


def _deng_priority_model_inputs() -> pd.DataFrame:
    rows = []
    for model_input_id, candidate_id, target_context in (
        ("clean_ls", "candidate:clean", "ls"),
        ("clean_viral", "candidate:clean", "viral"),
        ("cmv_ls", "candidate:cmv", "ls"),
        ("cmv_viral", "candidate:cmv", "viral"),
        ("old_ls", "candidate:old", "ls"),
        ("old_viral", "candidate:old", "viral"),
    ):
        rows.append(
            {
                "model_input_id": model_input_id,
                "model_id": model_input_id.replace("_", ":"),
                "candidate_id": candidate_id,
                "target_context": target_context,
                "candidate_tier": "medium",
                "triage_score": 4,
                "ls_clone_id": "duzagac_2026:RNF43-3_C1",
                "ls_epitope": "RNF43-3",
                "viral_antigen_species": "YFV",
                "target_label": target_context,
                "peptide": "TQLARFFPI",
                "hla": "HLA-A*02:01",
                "alphafold3_json": f"alphafold3/{model_input_id}.json",
                "multichain_fasta": f"fasta/{model_input_id}.fasta",
            }
        )

    return pd.DataFrame(rows)


def _write_boltz_run(root: Path, run_name: str) -> None:
    run_dir = root / run_name
    prediction_dir = run_dir / "outputs" / "files" / "prediction"
    prediction_dir.mkdir(parents=True)
    (run_dir / "run.json").write_text(
        json.dumps(
            {
                "id": "sab_pred_test",
                "status": "succeeded",
                "model": "boltz-2.1",
                "version": "v2026-03-01",
                "workspace_id": "ws_test",
                "created_at": "2026-11-26T10:00:00Z",
                "started_at": "2026-11-26T10:01:00Z",
                "completed_at": "2026-11-26T10:02:00Z",
                "expires_at": "2026-12-03T10:02:00Z",
                "error": None,
            }
        )
        + "\n",
        encoding="utf-8",
    )
    (prediction_dir / "metrics.json").write_text(
        json.dumps(
            {
                "best_sample": {
                    "metrics": {
                        "structure_confidence": 0.95,
                        "ptm": 0.96,
                        "iptm": 0.94,
                        "protein_iptm": 0.93,
                        "complex_plddt": 0.92,
                        "complex_iplddt": 0.91,
                        "complex_pde": 0.33,
                        "complex_ipde": 0.44,
                    }
                }
            }
        )
        + "\n",
        encoding="utf-8",
    )
    (prediction_dir / "sab_pred_test_predicted.cif").write_text(
        "data_model\n",
        encoding="utf-8",
    )
    (prediction_dir / "sample_0_pae.npz").write_bytes(b"NPZ")
