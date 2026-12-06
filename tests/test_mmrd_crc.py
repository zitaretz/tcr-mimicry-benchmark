from pathlib import Path

import pandas as pd

from tcrmimicry.mmrd_crc import (
    MMRD_CRC_BETA_GROUP_OVERLAP_COLUMNS,
    MMRD_CRC_BETA_GROUP_SUMMARY_COLUMNS,
    MMRD_CRC_IMMUNEACCESS_SAMPLE_COLUMNS,
    MMRD_CRC_TCR_BETA_COLUMNS,
    build_mmrd_crc_beta_group_overlap,
    build_mmrd_crc_beta_group_summary,
    build_mmrd_crc_immuneaccess_sample_manifest,
    normalize_adaptive_tcr_gene,
    normalize_immuneaccess_tcrb,
    normalize_immuneaccess_tcrb_files,
)


def test_normalize_immuneaccess_tcrb_keeps_productive_beta_rows() -> None:
    normalized = normalize_immuneaccess_tcrb(
        "CRC1",
        pd.DataFrame(
            {
                "aminoAcid": [" CASSA ", "CASSB", "CASSC"],
                "vGeneName": ["TCRBV05-05", "TCRBV07-02", ""],
                "jGeneName": ["TCRBJ01-06", "TCRBJ02-07", "TCRBJ01-01"],
                "templates": ["2", "3", "4"],
                "seq_reads": ["10", "", "7"],
                "frequency": ["0.2", "0.3", "0.4"],
                "productiveFrequency": ["0.25", "0.35", "0.45"],
                "frame_type": ["In", "Out", "In"],
            }
        ),
    )

    assert list(normalized.columns) == list(MMRD_CRC_TCR_BETA_COLUMNS)
    assert normalized.to_dict("records") == [
        {
            "sample_id": "CRC1",
            "cdr3b": "CASSA",
            "trbv": "TRBV5-5",
            "trbj": "TRBJ1-6",
            "templates": 2,
            "seq_reads": 10,
            "frequency": 0.2,
            "productive_frequency": 0.25,
        }
    ]


def test_normalize_immuneaccess_tcrb_files_uses_file_stems(tmp_path: Path) -> None:
    (tmp_path / "CRC1.tsv").write_text(
        "amino_acid\tv_gene\tj_gene\ttemplates\tproductive_frequency\n"
        "CASSA\tTCRBV05-05\tTCRBJ01-06\t2\t0.2\n"
    )

    normalized = normalize_immuneaccess_tcrb_files([tmp_path / "CRC1.tsv"])

    assert normalized["sample_id"].tolist() == ["CRC1"]
    assert normalized["cdr3b"].tolist() == ["CASSA"]
    assert normalized["trbv"].tolist() == ["TRBV5-5"]


def test_build_mmrd_crc_immuneaccess_sample_manifest_joins_sequence_results() -> None:
    manifest = build_mmrd_crc_immuneaccess_sample_manifest(
        browse_samples=[
            {
                "id": "sample-16",
                "name": "Tumor_DNA_16-2017611614",
                "displayName": "16_Primary_Tumor",
                "sequenceResultId": "seq-16",
                "species": "Human",
                "locus": "TCRB",
                "projects": [
                    {
                        "id": "5058a0bd-bd73-4db5-b94b-b90dc2a09ba9",
                        "name": "Diaz",
                        "tags": [
                            "HLA-A*0301",
                            "HLA-A*1101",
                            "HLA-B*1518",
                            "HLA-C*0704",
                            "Tumor",
                        ],
                    }
                ],
            },
            {
                "id": "pbmc-16",
                "name": "PBMC_DNA_16",
                "displayName": "16_Pre_treatment_PBMC",
                "sequenceResultId": "pbmc-seq",
                "species": "Human",
                "locus": "TCRB",
                "projects": [
                    {
                        "id": "5058a0bd-bd73-4db5-b94b-b90dc2a09ba9",
                        "name": "Diaz",
                        "tags": ["PBMC"],
                    }
                ],
            },
            {
                "id": "wrong-project",
                "name": "Tumor_DNA_16",
                "displayName": "16_Primary_Tumor",
                "sequenceResultId": "wrong-seq",
                "projects": [{"id": "other", "name": "Other"}],
            },
        ],
    )

    assert list(manifest.columns) == list(MMRD_CRC_IMMUNEACCESS_SAMPLE_COLUMNS)
    assert manifest.to_dict("records") == [
        {
            "sample_id": "16_Primary_Tumor",
            "immuneaccess_sample_id": "sample-16",
            "sequence_result_id": "seq-16",
            "export_sample_name": "Tumor_DNA_16-2017611614",
            "project_id": "5058a0bd-bd73-4db5-b94b-b90dc2a09ba9",
            "project_name": "Diaz",
            "species": "Human",
            "locus": "TCRB",
            "hla_a": "HLA-A*0301;HLA-A*1101",
            "hla_b": "HLA-B*1518",
            "hla_c": "HLA-C*0704",
            "tags": "HLA-A*0301;HLA-A*1101;HLA-B*1518;HLA-C*0704;Tumor",
        }
    ]


def test_build_mmrd_crc_beta_group_overlap_matches_exact_vj_keys() -> None:
    overlap = build_mmrd_crc_beta_group_overlap(
        tcrb=_tcrb(),
        beta_groups=_beta_groups(),
    )

    assert list(overlap.columns) == list(MMRD_CRC_BETA_GROUP_OVERLAP_COLUMNS)
    assert overlap.to_dict("records") == [
        {
            "sample_id": "CRC1",
            "beta_group_id": "group-a",
            "epitope_id": "RNF43-3",
            "hla": "HLA-A*02:01",
            "cdr3b": "CASSA",
            "trbv": "TRBV5-5",
            "trbj": "TRBJ1-6",
            "has_viral_neighbor": True,
            "has_exact_viral_cdr3b_reuse": True,
            "best_viral_antigen_species": "YFV",
            "best_viral_epitope": "LLWNGPMAV",
            "templates": 2,
            "seq_reads": 10,
            "frequency": 0.2,
            "productive_frequency": 0.25,
        }
    ]


def test_build_mmrd_crc_beta_group_summary_keeps_zero_rows() -> None:
    overlap = build_mmrd_crc_beta_group_overlap(
        tcrb=_tcrb(),
        beta_groups=_beta_groups(),
    )
    summary = build_mmrd_crc_beta_group_summary(_beta_groups(), overlap)

    assert list(summary.columns) == list(MMRD_CRC_BETA_GROUP_SUMMARY_COLUMNS)
    assert summary["beta_group_id"].tolist() == ["group-a", "group-b"]

    hit = summary.loc[summary["beta_group_id"].eq("group-a")].iloc[0]
    assert hit["mmrd_crc_beta_row_count"] == 1
    assert hit["mmrd_crc_sample_count"] == 1
    assert hit["mmrd_crc_templates"] == 2
    assert hit["mmrd_crc_sample_ids"] == "CRC1"

    miss = summary.loc[summary["beta_group_id"].eq("group-b")].iloc[0]
    assert miss["mmrd_crc_beta_row_count"] == 0
    assert miss["mmrd_crc_sample_ids"] == ""


def test_normalize_adaptive_tcr_gene_removes_leading_zeros() -> None:
    assert normalize_adaptive_tcr_gene("TCRBV05-05") == "TRBV5-5"
    assert normalize_adaptive_tcr_gene("TRBJ02-07") == "TRBJ2-7"


def _tcrb() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["CRC1", "CRC2"],
            "cdr3b": ["CASSA", "CASSA"],
            "trbv": ["TCRBV05-05", "TCRBV06-05"],
            "trbj": ["TCRBJ01-06", "TCRBJ01-06"],
            "templates": [2, 3],
            "seq_reads": [10, 11],
            "frequency": [0.2, 0.3],
            "productive_frequency": [0.25, 0.35],
        }
    )


def _beta_groups() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "beta_group_id": ["group-a", "group-b"],
            "epitope_id": ["RNF43-3", "MSH3"],
            "hla": ["HLA-A*02:01", "HLA-A*02:01"],
            "cdr3b": ["CASSA", "CASSB"],
            "trbv": ["TRBV5-5", "TRBV7-2"],
            "trbj": ["TRBJ1-6", "TRBJ2-7"],
            "has_viral_neighbor": [True, False],
            "has_exact_viral_cdr3b_reuse": [True, False],
            "best_viral_antigen_species": ["YFV", ""],
            "best_viral_epitope": ["LLWNGPMAV", ""],
        }
    )
