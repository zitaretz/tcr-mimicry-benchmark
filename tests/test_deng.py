from __future__ import annotations

import zipfile
from pathlib import Path

import pandas as pd

from tcrmimicry.deng import (
    DENG_ARCHIVE_FILE_COLUMNS,
    DENG_BETA_ATLAS_COHORT_BURDEN_COLUMNS,
    DENG_BETA_ATLAS_COHORT_SUMMARY_COLUMNS,
    DENG_BETA_ATLAS_COLUMNS,
    DENG_BETA_ATLAS_HLA_BETA_GROUP_COLUMNS,
    DENG_BETA_ATLAS_HLA_COHORT_EPITOPE_COLUMNS,
    DENG_BETA_ATLAS_HLA_COMPATIBLE_BURDEN_COLUMNS,
    DENG_BETA_ATLAS_HLA_COMPATIBLE_COHORT_SUMMARY_COLUMNS,
    DENG_BETA_ATLAS_HLA_EPITOPE_SUMMARY_COLUMNS,
    DENG_BETA_ATLAS_HLA_MATCH_COLUMNS,
    DENG_BETA_ATLAS_SAMPLE_BURDEN_COLUMNS,
    DENG_BETA_DRIVER_ALPHA_RESCUE_QUEUE_COLUMNS,
    DENG_BETA_DRIVER_ALPHA_SOURCE_AUDIT_COLUMNS,
    DENG_BETA_DRIVER_STRUCTURE_QUEUE_COLUMNS,
    DENG_SAMPLE_COLUMNS,
    DENG_SAMPLE_METADATA_COLUMNS,
    DENG_SPECIFICITY_BETA_GROUP_STATUS_DRIVER_COLUMNS,
    DENG_SPECIFICITY_COHORT_COLUMNS,
    DENG_SPECIFICITY_DIVERSITY_COLUMNS,
    DENG_SPECIFICITY_DIVERSITY_STATUS_MODEL_COLUMNS,
    DENG_SPECIFICITY_EPITOPE_COLUMNS,
    DENG_SPECIFICITY_EPITOPE_STATUS_MODEL_COLUMNS,
    DENG_SPECIFICITY_PROFILE_CLUSTER_COLUMNS,
    DENG_SPECIFICITY_PROFILE_CLUSTER_SUMMARY_COLUMNS,
    DENG_SPECIFICITY_PROFILE_COLUMNS,
    DENG_SPECIFICITY_SAMPLE_COLUMNS,
    DENG_SPECIFICITY_STATUS_MODEL_COLUMNS,
    DENG_STRUCTURE_PRIORITY_COLUMNS,
    DENG_TCR_BETA_COLUMNS,
    annotate_deng_beta_atlas_sample_burden,
    build_archive_file_inventory,
    build_deng_beta_atlas,
    build_deng_beta_atlas_cohort_summary,
    build_deng_beta_atlas_hla_beta_group_summary,
    build_deng_beta_atlas_hla_cohort_epitope_summary,
    build_deng_beta_atlas_hla_compatible_burden,
    build_deng_beta_atlas_hla_compatible_cohort_summary,
    build_deng_beta_atlas_hla_epitope_summary,
    build_deng_beta_atlas_sample_burden,
    build_deng_beta_driver_alpha_rescue_queue,
    build_deng_beta_driver_alpha_source_audit,
    build_deng_beta_driver_structure_queue,
    build_deng_specificity_beta_group_status_drivers,
    build_deng_specificity_cohort_summary,
    build_deng_specificity_diversity,
    build_deng_specificity_diversity_status_model,
    build_deng_specificity_epitope_matrix,
    build_deng_specificity_epitope_status_model,
    build_deng_specificity_profile_cluster_summary,
    build_deng_specificity_profile_clusters,
    build_deng_specificity_profile_matrix,
    build_deng_specificity_sample_summary,
    build_deng_specificity_status_model,
    build_deng_structure_priority_queue,
    build_deng_vdjdb_viral_beta_reference,
    build_sample_inventory,
    build_zenodo_file_manifest,
    format_deng_hla_allele,
    normalize_adaptive_tcr_gene,
    normalize_archive_member,
    normalize_deng_sample_metadata,
    normalize_immunoseq_beta_table,
    parse_archive_member,
)


def test_build_zenodo_file_manifest_extracts_record_file_metadata() -> None:
    manifest = build_zenodo_file_manifest(
        {
            "id": 13141052,
            "doi": "10.5281/zenodo.13141052",
            "title": "LS TCR cohort",
            "metadata": {"license": {"id": "cc-by-4.0"}},
            "files": [
                {
                    "key": "AB-TCR_ALL_277_samples.zip",
                    "size": 3550811271,
                    "checksum": "md5:f5c80d2f224ed369bfe24f567bc90ceb",
                    "links": {"self": "https://zenodo.org/file.zip"},
                }
            ],
        }
    )

    assert manifest["file_key"].tolist() == ["AB-TCR_ALL_277_samples.zip"]
    assert manifest["size_bytes"].tolist() == [3550811271]
    assert manifest["checksum_md5"].tolist() == ["f5c80d2f224ed369bfe24f567bc90ceb"]
    assert manifest["license"].tolist() == ["cc-by-4.0"]


def test_parse_archive_member_keeps_prefix_without_calling_it_status() -> None:
    assert parse_archive_member("AB-TCR_ALL_277_samples/P_ABDL85.tsv") == {
        "sample_id": "P_ABDL85",
        "sample_prefix": "P",
    }
    assert parse_archive_member("AB-TCR_ALL_277_samples/AC_ABDL94.tsv") == {
        "sample_id": "AC_ABDL94",
        "sample_prefix": "AC",
    }
    assert parse_archive_member("metadata.tsv") is None


def test_build_archive_file_inventory_lists_sample_tsv_members(tmp_path: Path) -> None:
    archive_path = tmp_path / "cohort.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr(
            "AB-TCR_ALL_277_samples/P_ABDL85.tsv",
            "amino_acid\tv_gene\tj_gene\nCASSA\tTCRBV05-05\tTCRBJ01-06\n",
        )
        archive.writestr("AB-TCR_ALL_277_samples/readme.txt", "skip")

    inventory = build_archive_file_inventory(archive_path)

    assert list(inventory.columns) == list(DENG_ARCHIVE_FILE_COLUMNS)
    assert inventory["archive_member"].tolist() == ["AB-TCR_ALL_277_samples/P_ABDL85.tsv"]
    assert inventory["sample_id"].tolist() == ["P_ABDL85"]


def test_build_sample_inventory_keeps_one_row_per_archive_member() -> None:
    archive_files = pd.DataFrame(
        {
            "archive_member": [
                "AB-TCR_ALL_277_samples/P_ABDL85.tsv",
                "AB-TCR_ALL_277_samples/S_ABDL121.tsv",
            ],
            "sample_id": ["P_ABDL85", "S_ABDL121"],
            "sample_prefix": ["P", "S"],
            "compressed_size_bytes": [10, 11],
            "uncompressed_size_bytes": [100, 110],
            "compression_method": [8, 8],
        }
    )

    samples = build_sample_inventory(archive_files)

    assert list(samples.columns) == list(DENG_SAMPLE_COLUMNS)
    assert samples["sample_id"].tolist() == ["P_ABDL85", "S_ABDL121"]


def test_normalize_deng_sample_metadata_cleans_supplement_statuses() -> None:
    metadata = normalize_deng_sample_metadata(
        pd.DataFrame(
            {
                "Sample ID": ["S_ABDL1", "C_ABDL2", ""],
                "Input material": [" Blood ", "PBMCs", "PBMCs"],
                "Institution": ["MDACC", "DFCI", "DFCI"],
                "Age": ["61", "", "70"],
                "Status MMRd Cancer": [" Survivor ", "Control ", "Previvor"],
                "MMRd Cancer type": ["CRC", pd.NA, ""],
                "Gender": ["F", "M", "F"],
                "Race": ["C", "AA", "C"],
                "MMRgene": ["MSH2", "", ""],
                "DNA Mutation": ["c.1del", "", ""],
                "Vital Status (Alive/Deceased)": ["Alive", "Alive", "Alive"],
                "HLA-A* Allele 1": ["A*02:01:01", "A*01:01:01", ""],
            }
        )
    )

    assert list(metadata.columns) == list(DENG_SAMPLE_METADATA_COLUMNS)
    assert metadata["sample_id"].tolist() == ["C_ABDL2", "S_ABDL1"]

    survivor = metadata.loc[metadata["sample_id"].eq("S_ABDL1")].iloc[0]
    assert survivor["sample_prefix"] == "S"
    assert survivor["input_material"] == "Blood"
    assert survivor["age"] == 61
    assert survivor["cohort_status"] == "Survivor"
    assert survivor["hla_a_1"] == "A*02:01:01"

    control = metadata.loc[metadata["sample_id"].eq("C_ABDL2")].iloc[0]
    assert control["cohort_status"] == "Control"
    assert pd.isna(control["age"])


def test_normalize_immunoseq_beta_table_keeps_productive_rows() -> None:
    normalized = normalize_immunoseq_beta_table(
        "P_ABDL85",
        pd.DataFrame(
            {
                "amino_acid": [" CASSA ", "CASSB", "", pd.NA],
                "v_gene": ["TCRBV05-05", "TCRBV07-02", "TCRBV01-01", "TCRBV02-01"],
                "j_gene": ["TCRBJ01-06", "TCRBJ02-07", "TCRBJ01-01", "TCRBJ01-02"],
                "templates": ["2", "3", "4", "5"],
                "seq_reads": ["10", "", "7", "8"],
                "frequency": ["0.2", "0.3", "0.4", "0.5"],
                "productive_frequency": ["0.25", "0.35", "0.45", "0.55"],
                "frame_type": ["In", "Out", "In", "In"],
            }
        ),
    )

    assert list(normalized.columns) == list(DENG_TCR_BETA_COLUMNS)
    assert normalized.to_dict("records") == [
        {
            "sample_id": "P_ABDL85",
            "cdr3b": "CASSA",
            "trbv": "TRBV5-5",
            "trbj": "TRBJ1-6",
            "templates": 2,
            "seq_reads": 10,
            "frequency": 0.2,
            "productive_frequency": 0.25,
        }
    ]


def test_normalize_archive_member_reads_zip_tsv(tmp_path: Path) -> None:
    archive_path = tmp_path / "cohort.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr(
            "AB-TCR_ALL_277_samples/S_ABDL121.tsv",
            "sample_name\tamino_acid\tv_gene\tj_gene\ttemplates\tseq_reads"
            "\tfrequency\tproductive_frequency\tframe_type"
            "\nS_ABDL121\tCASSLEMGRNSPLHF\tTCRBV05-05\tTCRBJ01-06\t1\t\t"
            "6.19E-05\t7.84E-05\tIn\n",
        )

        normalized = normalize_archive_member(archive, "AB-TCR_ALL_277_samples/S_ABDL121.tsv")

    assert normalized["sample_id"].tolist() == ["S_ABDL121"]
    assert normalized["cdr3b"].tolist() == ["CASSLEMGRNSPLHF"]
    assert normalized["trbv"].tolist() == ["TRBV5-5"]


def test_normalize_adaptive_tcr_gene_removes_adaptive_leading_zeros() -> None:
    assert normalize_adaptive_tcr_gene("TCRBV05-05") == "TRBV5-5"
    assert normalize_adaptive_tcr_gene("TCRBJ02-07") == "TRBJ2-7"


def test_build_deng_beta_atlas_normalizes_exact_vj_keys() -> None:
    atlas = build_deng_beta_atlas(
        pd.DataFrame(
            {
                "beta_group_id": ["group-a", "group-b"],
                "epitope_id": ["RNF43-3", "MSH3"],
                "hla": ["HLA-A*02:01", "HLA-A*02:01"],
                "cdr3b": [" cassa ", ""],
                "trbv": ["TCRBV05-05", "TCRBV07-02"],
                "trbj": ["TCRBJ01-06", "TCRBJ02-07"],
                "has_viral_neighbor": ["true", "false"],
                "has_exact_viral_cdr3b_reuse": [1, 0],
            }
        )
    )

    assert list(atlas.columns) == list(DENG_BETA_ATLAS_COLUMNS)
    assert atlas.to_dict("records") == [
        {
            "beta_group_id": "group-a",
            "epitope_id": "RNF43-3",
            "hla": "HLA-A*02:01",
            "cdr3b": "CASSA",
            "trbv": "TRBV5-5",
            "trbj": "TRBJ1-6",
            "has_viral_neighbor": True,
            "has_exact_viral_cdr3b_reuse": True,
        }
    ]


def test_build_deng_vdjdb_viral_beta_reference_keeps_unique_vj_keys() -> None:
    reference = build_deng_vdjdb_viral_beta_reference(
        pd.DataFrame(
            {
                "cdr3b": ["CASSA", "CASSA", "CASSB"],
                "trbv": ["TCRBV05-05", "TCRBV05-05", ""],
                "trbj": ["TCRBJ01-06", "TCRBJ01-06", "TCRBJ02-07"],
            }
        )
    )

    assert reference.to_dict("records") == [
        {"cdr3b": "CASSA", "trbv": "TRBV5-5", "trbj": "TRBJ1-6"}
    ]


def test_build_deng_beta_atlas_sample_burden_scores_chunked_matches() -> None:
    dengue_beta_rows = pd.DataFrame(
        {
            "sample_id": [
                "P_ABDL85",
                "P_ABDL85",
                "P_ABDL85",
                "S_ABDL121",
            ],
            "cdr3b": ["CASSA", "CASSB", "CASSX", "CASSV"],
            "trbv": ["TCRBV05-05", "TCRBV07-02", "TCRBV09-01", "TCRBV06-04"],
            "trbj": ["TCRBJ01-06", "TCRBJ02-07", "TCRBJ01-01", "TCRBJ02-01"],
            "templates": [2, 3, 5, 7],
            "seq_reads": [20, 30, 50, 70],
        }
    )
    beta_atlas = build_deng_beta_atlas(
        pd.DataFrame(
            {
                "beta_group_id": ["group-a", "group-b", "group-c"],
                "epitope_id": ["RNF43-3", "TGFBR2-4", "MSH3"],
                "hla": ["HLA-A*02:01", "HLA-B*07:02", "HLA-A*02:01"],
                "cdr3b": ["CASSA", "CASSA", "CASSB"],
                "trbv": ["TRBV5-5", "TRBV5-5", "TRBV7-2"],
                "trbj": ["TRBJ1-6", "TRBJ1-6", "TRBJ2-7"],
                "has_viral_neighbor": [True, False, False],
                "has_exact_viral_cdr3b_reuse": [True, False, False],
            }
        )
    )
    viral_reference = build_deng_vdjdb_viral_beta_reference(
        pd.DataFrame(
            {
                "cdr3b": ["CASSV"],
                "trbv": ["TRBV6-4"],
                "trbj": ["TRBJ2-1"],
            }
        )
    )

    burden = build_deng_beta_atlas_sample_burden(
        deng_betas=[dengue_beta_rows.iloc[:2], dengue_beta_rows.iloc[2:]],
        samples=pd.DataFrame(
            {
                "sample_id": ["P_ABDL85", "S_ABDL121", "C_ABDL11"],
                "sample_prefix": ["P", "S", "C"],
            }
        ),
        beta_atlas=beta_atlas,
        viral_beta_reference=viral_reference,
    )

    assert list(burden.columns) == list(DENG_BETA_ATLAS_SAMPLE_BURDEN_COLUMNS)

    p_sample = burden.loc[burden["sample_id"].eq("P_ABDL85")].iloc[0]
    assert p_sample["productive_beta_rows"] == 3
    assert p_sample["productive_templates"] == 10
    assert p_sample["recurrent_ls_beta_rows"] == 2
    assert p_sample["recurrent_ls_beta_templates"] == 5
    assert p_sample["recurrent_ls_beta_groups"] == 3
    assert p_sample["recurrent_ls_epitopes"] == 3
    assert p_sample["viral_neighbor_ls_beta_rows"] == 1
    assert p_sample["exact_viral_reuse_ls_beta_groups"] == 1
    assert p_sample["recurrent_ls_beta_rows_per_million"] == 666666.6666666666
    assert p_sample["recurrent_ls_beta_template_fraction"] == 0.5

    s_sample = burden.loc[burden["sample_id"].eq("S_ABDL121")].iloc[0]
    assert s_sample["vdjdb_viral_beta_rows"] == 1
    assert s_sample["vdjdb_viral_beta_templates"] == 7

    c_sample = burden.loc[burden["sample_id"].eq("C_ABDL11")].iloc[0]
    assert c_sample["productive_beta_rows"] == 0
    assert c_sample["recurrent_ls_beta_rows_per_million"] == 0.0


def test_annotate_deng_beta_atlas_sample_burden_attaches_true_status() -> None:
    annotated = annotate_deng_beta_atlas_sample_burden(
        pd.DataFrame(
            {
                "sample_id": ["S_ABDL1"],
                "sample_prefix": ["S"],
                "productive_beta_rows": [100],
                "productive_templates": [120],
                "productive_seq_reads": [0],
                "recurrent_ls_beta_rows": [2],
                "recurrent_ls_beta_templates": [2],
                "recurrent_ls_beta_groups": [2],
                "recurrent_ls_epitopes": [1],
                "recurrent_ls_beta_rows_per_million": [20000.0],
                "recurrent_ls_beta_template_fraction": [0.0167],
                "viral_neighbor_ls_beta_rows": [1],
                "viral_neighbor_ls_beta_templates": [1],
                "viral_neighbor_ls_beta_groups": [1],
                "viral_neighbor_ls_epitopes": [1],
                "viral_neighbor_ls_beta_rows_per_million": [10000.0],
                "viral_neighbor_ls_beta_template_fraction": [0.0083],
                "exact_viral_reuse_ls_beta_rows": [1],
                "exact_viral_reuse_ls_beta_templates": [1],
                "exact_viral_reuse_ls_beta_groups": [1],
                "exact_viral_reuse_ls_epitopes": [1],
                "exact_viral_reuse_ls_beta_rows_per_million": [10000.0],
                "exact_viral_reuse_ls_beta_template_fraction": [0.0083],
                "vdjdb_viral_beta_rows": [5],
                "vdjdb_viral_beta_templates": [5],
                "vdjdb_viral_beta_rows_per_million": [50000.0],
                "vdjdb_viral_beta_template_fraction": [0.0417],
            }
        ),
        pd.DataFrame(
            {
                **{column: [""] for column in DENG_SAMPLE_METADATA_COLUMNS},
                "sample_id": ["S_ABDL1"],
                "sample_prefix": ["S"],
                "input_material": ["Blood"],
                "age": [61],
                "cohort_status": ["Previvor"],
            }
        ),
    )

    assert list(annotated.columns) == list(DENG_BETA_ATLAS_COHORT_BURDEN_COLUMNS)
    assert annotated["sample_id"].tolist() == ["S_ABDL1"]
    assert annotated["cohort_status"].tolist() == ["Previvor"]


def test_build_deng_beta_atlas_cohort_summary_groups_status_and_material() -> None:
    summary = build_deng_beta_atlas_cohort_summary(
        pd.DataFrame(
            {
                "sample_id": ["C1", "C2", "P1", "S1"],
                "cohort_status": ["Control", "Control", "Previvor", "Survivor"],
                "input_material": ["Blood", "Blood", "PBMCs", "Blood"],
                "recurrent_ls_beta_rows": [0, 3, 5, 7],
                "viral_neighbor_ls_beta_rows": [0, 2, 4, 6],
                "exact_viral_reuse_ls_beta_rows": [0, 1, 0, 2],
                "recurrent_ls_beta_rows_per_million": [0.0, 30.0, 50.0, 70.0],
                "viral_neighbor_ls_beta_rows_per_million": [0.0, 20.0, 40.0, 60.0],
                "exact_viral_reuse_ls_beta_rows_per_million": [0.0, 10.0, 0.0, 20.0],
                "vdjdb_viral_beta_rows_per_million": [1000.0, 1200.0, 900.0, 800.0],
            }
        )
    )

    assert list(summary.columns) == list(DENG_BETA_ATLAS_COHORT_SUMMARY_COLUMNS)

    control = summary.loc[summary["cohort_status"].eq("Control")].iloc[0]
    assert control["sample_count"] == 2
    assert control["viral_neighbor_ls_positive_samples"] == 1
    assert control["exact_viral_reuse_ls_positive_samples"] == 1
    assert control["viral_neighbor_ls_beta_rows"] == 2
    assert control["viral_neighbor_ls_beta_rows_per_million_median"] == 10.0


def test_format_deng_hla_allele_collapses_to_two_fields() -> None:
    assert format_deng_hla_allele("A*02:01:01") == "HLA-A*02:01"
    assert format_deng_hla_allele("HLA-B*07:02") == "HLA-B*07:02"
    assert format_deng_hla_allele("B*07:02:14") == "HLA-B*07:02"
    assert format_deng_hla_allele("") == ""


def test_build_deng_beta_atlas_hla_compatible_burden_filters_by_donor_hla() -> None:
    deng_beta_rows = pd.DataFrame(
        {
            "sample_id": ["P_ABDL85", "P_ABDL85", "P_ABDL85", "S_ABDL121"],
            "cdr3b": ["CASSA", "CASSB", "CASSX", "CASSV"],
            "trbv": ["TCRBV05-05", "TCRBV07-02", "TCRBV09-01", "TCRBV06-04"],
            "trbj": ["TCRBJ01-06", "TCRBJ02-07", "TCRBJ01-01", "TCRBJ02-01"],
            "templates": [2, 3, 5, 7],
            "seq_reads": [20, 30, 50, 70],
        }
    )
    beta_atlas = build_deng_beta_atlas(
        pd.DataFrame(
            {
                "beta_group_id": ["group-a", "group-b", "group-c"],
                "epitope_id": ["RNF43-3", "TGFBR2-4", "MSH3"],
                "hla": ["HLA-A*02:01", "HLA-B*07:02", "HLA-A*02:01"],
                "cdr3b": ["CASSA", "CASSA", "CASSB"],
                "trbv": ["TRBV5-5", "TRBV5-5", "TRBV7-2"],
                "trbj": ["TRBJ1-6", "TRBJ1-6", "TRBJ2-7"],
                "has_viral_neighbor": [True, False, False],
                "has_exact_viral_cdr3b_reuse": [True, False, False],
            }
        )
    )
    viral_reference = build_deng_vdjdb_viral_beta_reference(
        pd.DataFrame(
            {
                "cdr3b": ["CASSV"],
                "trbv": ["TRBV6-4"],
                "trbj": ["TRBJ2-1"],
            }
        )
    )
    metadata = pd.DataFrame(
        {
            **{column: ["", "", ""] for column in DENG_SAMPLE_METADATA_COLUMNS},
            "sample_id": ["P_ABDL85", "S_ABDL121", "C_ABDL11"],
            "sample_prefix": ["P", "S", "C"],
            "input_material": ["Blood", "Blood", "Blood"],
            "age": [40, 50, 60],
            "cohort_status": ["Previvor", "Survivor", "Control"],
            "hla_a_1": ["A*02:01:01", "A*01:01:01", "A*02:01:01"],
            "hla_a_2": ["A*03:01:01", "A*03:01:01", "A*03:01:01"],
            "hla_b_1": ["B*08:01:01", "B*07:02:01", "B*08:01:01"],
            "hla_b_2": ["B*15:01:01", "B*15:01:01", "B*15:01:01"],
        }
    )

    burden, matches = build_deng_beta_atlas_hla_compatible_burden(
        deng_betas=[deng_beta_rows.iloc[:2], deng_beta_rows.iloc[2:]],
        samples=pd.DataFrame(
            {
                "sample_id": ["P_ABDL85", "S_ABDL121", "C_ABDL11"],
                "sample_prefix": ["P", "S", "C"],
            }
        ),
        metadata=metadata,
        beta_atlas=beta_atlas,
        viral_beta_reference=viral_reference,
    )

    assert list(burden.columns) == list(DENG_BETA_ATLAS_HLA_COMPATIBLE_BURDEN_COLUMNS)
    assert list(matches.columns) == list(DENG_BETA_ATLAS_HLA_MATCH_COLUMNS)

    p_sample = burden.loc[burden["sample_id"].eq("P_ABDL85")].iloc[0]
    assert p_sample["recurrent_ls_beta_rows"] == 2
    assert p_sample["recurrent_ls_beta_groups"] == 3
    assert p_sample["hla_compatible_recurrent_ls_beta_rows"] == 2
    assert p_sample["hla_compatible_recurrent_ls_beta_groups"] == 2
    assert p_sample["hla_compatible_viral_neighbor_ls_beta_rows"] == 1
    assert p_sample["hla_compatible_exact_viral_reuse_ls_beta_groups"] == 1
    assert p_sample["hla_compatible_recurrent_ls_beta_rows_per_million"] == (666666.6666666666)

    s_sample = burden.loc[burden["sample_id"].eq("S_ABDL121")].iloc[0]
    assert s_sample["vdjdb_viral_beta_rows"] == 1
    assert s_sample["hla_compatible_recurrent_ls_beta_rows"] == 0

    p_group_b = matches.loc[matches["beta_group_id"].eq("group-b")].iloc[0]
    assert bool(p_group_b["donor_has_hla"]) is False


def test_build_deng_beta_atlas_hla_compatible_cohort_summary_groups_status() -> None:
    summary = build_deng_beta_atlas_hla_compatible_cohort_summary(
        pd.DataFrame(
            {
                "sample_id": ["C1", "C2", "P1", "S1"],
                "cohort_status": ["Control", "Control", "Previvor", "Survivor"],
                "input_material": ["Blood", "Blood", "PBMCs", "Blood"],
                "recurrent_ls_beta_rows": [0, 3, 5, 7],
                "viral_neighbor_ls_beta_rows": [0, 2, 4, 6],
                "exact_viral_reuse_ls_beta_rows": [0, 1, 0, 2],
                "recurrent_ls_beta_rows_per_million": [0.0, 30.0, 50.0, 70.0],
                "viral_neighbor_ls_beta_rows_per_million": [0.0, 20.0, 40.0, 60.0],
                "exact_viral_reuse_ls_beta_rows_per_million": [
                    0.0,
                    10.0,
                    0.0,
                    20.0,
                ],
                "vdjdb_viral_beta_rows_per_million": [1000.0, 1200.0, 900.0, 800.0],
                "hla_compatible_recurrent_ls_beta_rows": [0, 2, 0, 3],
                "hla_compatible_viral_neighbor_ls_beta_rows": [0, 1, 0, 3],
                "hla_compatible_exact_viral_reuse_ls_beta_rows": [0, 1, 0, 1],
                "hla_compatible_recurrent_ls_beta_rows_per_million": [
                    0.0,
                    20.0,
                    0.0,
                    30.0,
                ],
                "hla_compatible_viral_neighbor_ls_beta_rows_per_million": [
                    0.0,
                    10.0,
                    0.0,
                    30.0,
                ],
                "hla_compatible_exact_viral_reuse_ls_beta_rows_per_million": [
                    0.0,
                    10.0,
                    0.0,
                    10.0,
                ],
            }
        )
    )

    assert list(summary.columns) == list(DENG_BETA_ATLAS_HLA_COMPATIBLE_COHORT_SUMMARY_COLUMNS)

    control = summary.loc[summary["cohort_status"].eq("Control")].iloc[0]
    assert control["sample_count"] == 2
    assert control["hla_compatible_viral_neighbor_ls_positive_samples"] == 1
    assert control["hla_compatible_viral_neighbor_ls_beta_rows"] == 1
    assert control["hla_compatible_viral_neighbor_ls_beta_rows_per_million_median"] == 5.0


def test_build_deng_beta_atlas_hla_epitope_summary_filters_compatible_hits() -> None:
    summary = build_deng_beta_atlas_hla_epitope_summary(_deng_hla_matches())

    assert list(summary.columns) == list(DENG_BETA_ATLAS_HLA_EPITOPE_SUMMARY_COLUMNS)

    rnf43 = summary.loc[summary["epitope_id"].eq("RNF43-3")].iloc[0]
    assert rnf43["hla"] == "HLA-A*02:01"
    assert rnf43["hla_compatible_match_rows"] == 2
    assert rnf43["viral_neighbor_match_rows"] == 1
    assert rnf43["exact_viral_reuse_match_rows"] == 1
    assert rnf43["templates"] == 5
    assert rnf43["beta_group_count"] == 2
    assert rnf43["sample_count"] == 2
    assert rnf43["blood_sample_count"] == 1
    assert rnf43["pbmc_sample_count"] == 1
    assert rnf43["control_sample_count"] == 1
    assert rnf43["previvor_sample_count"] == 1
    assert rnf43["survivor_sample_count"] == 0


def test_build_deng_beta_atlas_hla_cohort_epitope_summary_adds_denominators() -> None:
    summary = build_deng_beta_atlas_hla_cohort_epitope_summary(
        _deng_hla_matches(),
        pd.DataFrame(
            {
                "sample_id": ["C1", "C2", "P1", "S1"],
                "cohort_status": ["Control", "Control", "Previvor", "Survivor"],
                "input_material": ["PBMCs", "PBMCs", "Blood", "Blood"],
            }
        ),
    )

    assert list(summary.columns) == list(DENG_BETA_ATLAS_HLA_COHORT_EPITOPE_COLUMNS)

    control = summary.loc[
        summary["epitope_id"].eq("RNF43-3") & summary["cohort_status"].eq("Control")
    ].iloc[0]
    assert control["input_material"] == "PBMCs"
    assert control["cohort_sample_count"] == 2
    assert control["positive_sample_count"] == 1
    assert control["positive_sample_fraction"] == 0.5


def test_build_deng_beta_atlas_hla_beta_group_summary_adds_model_tags() -> None:
    summary = build_deng_beta_atlas_hla_beta_group_summary(
        _deng_hla_matches(),
        pd.DataFrame(
            {
                "beta_group_id": ["group-a", "group-b"],
                "has_viral_neighbor": [True, False],
                "has_exact_viral_cdr3b_reuse": [True, False],
                "exact_viral_cdr3b_reuse_count": [1, 0],
                "viral_neighbor_count": [25, 0],
                "unique_viral_species": [3, 0],
                "nearest_cdr3b_edit_distance": [0, 3],
                "best_cdr3b_edit_similarity": [1.0, 0.75],
                "best_peptide_edit_similarity": [0.0, 0.2],
                "best_viral_antigen_species": ["YFV", "EBV"],
                "best_viral_epitope": ["LLWNGPMAV", "RPPIFIRRL"],
            }
        ),
        pd.DataFrame(
            {
                "candidate_id": ["candidate-a", "candidate-b"],
                "ls_epitope": ["RNF43-3", "RNF43-3"],
                "ls_hla": ["HLA-A*02:01", "HLA-A*02:01"],
                "ls_cdr3b": ["CASSA", "CASSB"],
                "ls_trbv": ["TRBV5-5", "TRBV5-5"],
                "ls_trbj": ["TRBJ1-6", "TRBJ1-6"],
                "viral_antigen_species": ["YFV", "EBV"],
                "structure_ready": [True, False],
            }
        ),
        pd.DataFrame(
            {
                "candidate_id": ["candidate-a"],
                "boltz_status": ["succeeded"],
            }
        ),
    )

    assert list(summary.columns) == list(DENG_BETA_ATLAS_HLA_BETA_GROUP_COLUMNS)

    group_a = summary.loc[summary["beta_group_id"].eq("group-a")].iloc[0]
    assert group_a["hla_compatible_match_rows"] == 1
    assert group_a["viral_neighbor_match_rows"] == 1
    assert group_a["exact_viral_reuse_match_rows"] == 1
    assert group_a["templates"] == 2
    assert group_a["sample_count"] == 1
    assert group_a["blood_sample_count"] == 1
    assert bool(group_a["has_viral_neighbor"]) is True
    assert group_a["structure_ready_candidate_count"] == 1
    assert group_a["boltz_succeeded_candidate_count"] == 1
    assert group_a["modeled_viral_species"] == "YFV"


def test_build_deng_specificity_profile_matrix_adds_rarefied_hits() -> None:
    matrix = build_deng_specificity_profile_matrix(
        matches=_deng_hla_matches(),
        burden=_deng_specificity_burden(),
        beta_group_summary=_deng_specificity_beta_groups(),
        rarefaction_depth=10,
    )

    assert list(matrix.columns) == list(DENG_SPECIFICITY_PROFILE_COLUMNS)
    assert matrix.shape[0] == 4

    p_group_a = matrix.loc[
        matrix["sample_id"].eq("P1") & matrix["beta_group_id"].eq("group-a")
    ].iloc[0]
    assert bool(p_group_a["donor_has_hla"]) is True
    assert p_group_a["viral_neighbor_match_rows"] == 1
    assert p_group_a["exact_viral_reuse_match_rows"] == 1
    assert p_group_a["boltz_modeled_viral_neighbor_match_rows"] == 1
    assert 0 < p_group_a["rarefied_viral_neighbor_match_probability"] < 1

    s_group_a = matrix.loc[
        matrix["sample_id"].eq("S1") & matrix["beta_group_id"].eq("group-a")
    ].iloc[0]
    assert bool(s_group_a["donor_has_hla"]) is False
    assert s_group_a["hla_compatible_match_rows"] == 0


def test_build_deng_specificity_epitope_and_sample_summaries() -> None:
    profile = build_deng_specificity_profile_matrix(
        matches=_deng_hla_matches(),
        burden=_deng_specificity_burden(),
        beta_group_summary=_deng_specificity_beta_groups(),
        rarefaction_depth=10,
    )
    epitope = build_deng_specificity_epitope_matrix(profile)
    sample = build_deng_specificity_sample_summary(epitope)
    cohort = build_deng_specificity_cohort_summary(sample)

    assert list(epitope.columns) == list(DENG_SPECIFICITY_EPITOPE_COLUMNS)
    assert list(sample.columns) == list(DENG_SPECIFICITY_SAMPLE_COLUMNS)
    assert list(cohort.columns) == list(DENG_SPECIFICITY_COHORT_COLUMNS)

    p_sample = sample.loc[sample["sample_id"].eq("P1")].iloc[0]
    assert p_sample["viral_neighbor_beta_groups"] == 1
    assert p_sample["viral_neighbor_epitopes"] == 1
    assert p_sample["exact_viral_reuse_beta_groups"] == 1
    assert p_sample["boltz_modeled_viral_neighbor_beta_groups"] == 1

    previvor = cohort.loc[cohort["cohort_status"].eq("Previvor")].iloc[0]
    assert previvor["sample_count"] == 1
    assert previvor["positive_sample_count"] == 1
    assert previvor["median_viral_neighbor_beta_groups"] == 1


def test_build_deng_specificity_status_model_permutates_within_material() -> None:
    model = build_deng_specificity_status_model(
        _deng_specificity_sample_summary(),
        permutations=20,
        seed=3,
    )

    assert list(model.columns) == list(DENG_SPECIFICITY_STATUS_MODEL_COLUMNS)
    assert model.shape[0] == 9
    assert set(model["permutation_count"]) == {20}

    previvor_control = model.loc[
        model["endpoint"].eq("rarefied_viral_neighbor_beta_groups")
        & model["contrast"].eq("Previvor_minus_Control")
    ].iloc[0]
    assert previvor_control["first_sample_count"] == 2
    assert previvor_control["second_sample_count"] == 2
    assert previvor_control["material_count"] == 2
    assert previvor_control["first_material_adjusted_mean"] == 2.0
    assert previvor_control["second_material_adjusted_mean"] == 0.0
    assert previvor_control["observed_material_adjusted_diff"] == 2.0
    assert 0.0 < previvor_control["p_value_two_sided"] <= 1.0


def test_build_deng_specificity_diversity_scores_profile_evenness() -> None:
    diversity = build_deng_specificity_diversity(
        _deng_specificity_diversity_profile()
    )

    assert list(diversity.columns) == list(DENG_SPECIFICITY_DIVERSITY_COLUMNS)

    even_sample = diversity.loc[diversity["sample_id"].eq("P1")].iloc[0]
    assert even_sample["viral_neighbor_signal_sum"] == 0.4
    assert even_sample["viral_neighbor_positive_beta_groups"] == 2
    assert round(even_sample["viral_neighbor_profile_shannon"], 6) == 0.693147
    assert round(even_sample["viral_neighbor_profile_effective_beta_groups"], 6) == 2.0
    assert round(even_sample["viral_neighbor_profile_gini_simpson"], 6) == 0.5
    assert even_sample["viral_neighbor_profile_evenness"] == 1.0
    assert even_sample["viral_neighbor_top_beta_group_share"] == 0.5

    single_sample = diversity.loc[diversity["sample_id"].eq("S1")].iloc[0]
    assert single_sample["viral_neighbor_profile_effective_beta_groups"] == 1.0
    assert single_sample["viral_neighbor_profile_evenness"] == 1.0
    assert single_sample["viral_neighbor_top_beta_group_share"] == 1.0

    zero_sample = diversity.loc[diversity["sample_id"].eq("C1")].iloc[0]
    assert zero_sample["viral_neighbor_signal_sum"] == 0.0
    assert zero_sample["viral_neighbor_positive_beta_groups"] == 0
    assert zero_sample["viral_neighbor_profile_effective_beta_groups"] == 0.0


def test_build_deng_specificity_diversity_status_model_reuses_material_model() -> None:
    model = build_deng_specificity_diversity_status_model(
        _deng_specificity_diversity(),
        permutations=20,
        seed=7,
    )

    assert list(model.columns) == list(DENG_SPECIFICITY_DIVERSITY_STATUS_MODEL_COLUMNS)
    assert model.shape[0] == 12
    assert set(model["permutation_count"]) == {20}
    assert set(model["endpoint"]) == {
        "viral_neighbor_signal_sum",
        "viral_neighbor_profile_effective_beta_groups",
        "viral_neighbor_profile_evenness",
        "viral_neighbor_top_beta_group_share",
    }

    signal_sum = model.loc[
        model["endpoint"].eq("viral_neighbor_signal_sum")
        & model["contrast"].eq("Previvor_minus_Control")
    ].iloc[0]
    assert signal_sum["first_sample_count"] == 2
    assert signal_sum["second_sample_count"] == 2
    assert signal_sum["material_count"] == 2
    assert round(signal_sum["observed_material_adjusted_diff"], 6) == 0.6


def test_build_deng_specificity_profile_clusters_groups_nonempty_profiles() -> None:
    clusters = build_deng_specificity_profile_clusters(
        _deng_specificity_cluster_profile(),
        n_clusters=2,
    )
    summary = build_deng_specificity_profile_cluster_summary(clusters)

    assert list(clusters.columns) == list(DENG_SPECIFICITY_PROFILE_CLUSTER_COLUMNS)
    assert list(summary.columns) == list(DENG_SPECIFICITY_PROFILE_CLUSTER_SUMMARY_COLUMNS)
    assert clusters.shape[0] == 4
    assert summary.shape[0] == 3

    zero_sample = clusters.loc[clusters["sample_id"].eq("C1")].iloc[0]
    assert zero_sample["profile_cluster"] == "C00_no_signal"
    assert zero_sample["viral_neighbor_signal_sum"] == 0.0
    assert zero_sample["dominant_beta_group_id"] == ""

    p1 = clusters.loc[clusters["sample_id"].eq("P1")].iloc[0]
    assert p1["dominant_beta_group_id"] == "group-a"
    assert p1["dominant_epitope_id"] == "RNF43-3"
    assert p1["dominant_signal_share"] == 1.0

    positive = clusters.loc[clusters["profile_cluster"].ne("C00_no_signal")]
    assert set(positive["profile_cluster"]) == {"C01", "C02"}
    assert summary["sample_count"].sum() == 4
    assert summary["survivor_sample_count"].sum() == 1


def test_build_deng_specificity_epitope_status_model_uses_hla_carriers() -> None:
    model = build_deng_specificity_epitope_status_model(
        _deng_specificity_epitope_status_matrix(),
        permutations=20,
        seed=5,
    )

    assert list(model.columns) == list(DENG_SPECIFICITY_EPITOPE_STATUS_MODEL_COLUMNS)
    assert model.shape[0] == 12
    assert set(model["epitope_id"]) == {"MSH3", "RNF43-3"}
    assert set(model["permutation_count"]) == {20}

    rnf43_previvor_control = model.loc[
        model["epitope_id"].eq("RNF43-3")
        & model["endpoint"].eq("rarefied_viral_neighbor_beta_groups")
        & model["contrast"].eq("Previvor_minus_Control")
    ].iloc[0]
    assert rnf43_previvor_control["first_sample_count"] == 2
    assert rnf43_previvor_control["second_sample_count"] == 2
    assert rnf43_previvor_control["observed_material_adjusted_diff"] == 2.0

    msh3_previvor_control = model.loc[
        model["epitope_id"].eq("MSH3")
        & model["endpoint"].eq("rarefied_viral_neighbor_beta_groups")
        & model["contrast"].eq("Previvor_minus_Control")
    ].iloc[0]
    assert msh3_previvor_control["first_sample_count"] == 2
    assert msh3_previvor_control["second_sample_count"] == 0
    assert msh3_previvor_control["material_count"] == 0


def test_build_deng_specificity_beta_group_status_drivers_ranks_differences() -> None:
    drivers = build_deng_specificity_beta_group_status_drivers(
        _deng_specificity_beta_group_driver_matrix()
    )

    assert list(drivers.columns) == list(DENG_SPECIFICITY_BETA_GROUP_STATUS_DRIVER_COLUMNS)
    assert drivers.shape[0] == 6
    assert drivers["abs_observed_material_adjusted_diff"].is_monotonic_decreasing

    top = drivers.iloc[0]
    assert top["beta_group_id"] == "group-a"
    assert top["contrast"] == "Previvor_minus_Control"
    assert top["first_positive_sample_count"] == 1
    assert top["second_positive_sample_count"] == 0
    assert top["first_match_rows"] == 1
    assert top["observed_material_adjusted_diff"] == 1.0


def test_build_deng_structure_priority_queue_ranks_ready_unmodeled_rows() -> None:
    queue = build_deng_structure_priority_queue(
        hla_beta_group_summary=pd.DataFrame(
            {
                "beta_group_id": ["group-a", "group-b", "group-c"],
                "epitope_id": ["RNF43-3", "TGFBR2-4", "RNF43-3"],
                "hla": ["HLA-A*02:01", "HLA-B*07:02", "HLA-A*02:01"],
                "cdr3b": ["CASSA", "CASSB", "CASSC"],
                "trbv": ["TRBV5-5", "TRBV7-9", "TRBV6-4"],
                "trbj": ["TRBJ1-6", "TRBJ2-7", "TRBJ2-2"],
                "hla_compatible_match_rows": [9, 4, 12],
                "viral_neighbor_match_rows": [9, 4, 12],
                "exact_viral_reuse_match_rows": [9, 0, 0],
                "sample_count": [5, 2, 8],
                "blood_sample_count": [2, 1, 3],
                "pbmc_sample_count": [3, 1, 5],
                "control_sample_count": [1, 0, 2],
                "previvor_sample_count": [2, 1, 4],
                "survivor_sample_count": [2, 1, 2],
                "templates": [20, 10, 30],
            }
        ),
        candidate_shortlist=pd.DataFrame(
            {
                "candidate_id": ["candidate-ready", "candidate-modeled"],
                "candidate_tier": ["exact_vj_reuse", "medium"],
                "triage_score": [7, 12],
                "ls_clone_id": ["duzagac_2026:RNF43-3_C1", "duzagac_2026:RNF43-3_C2"],
                "ls_epitope": ["TGFBR2-4", "RNF43-3"],
                "ls_hla": ["HLA-B*07:02", "HLA-A*02:01"],
                "viral_antigen_species": ["EBV", "YFV"],
                "viral_epitope": ["RPPIFIRRL", "LLWNGPMAV"],
                "viral_source_record": ["vdjdb:1", "vdjdb:2"],
                "ls_cdr3a": ["CAVA", "CAVB"],
                "ls_trav": ["TRAV1-1", "TRAV1-2"],
                "ls_traj": ["TRAJ1", "TRAJ2"],
                "ls_cdr3b": ["CASSB", "CASSA"],
                "ls_trbv": ["TRBV7-9", "TRBV5-5"],
                "ls_trbj": ["TRBJ2-7", "TRBJ1-6"],
                "viral_cdr3a": ["CAVV", "CAVY"],
                "viral_trav": ["TRAV2", "TRAV3"],
                "viral_traj": ["TRAJ3", "TRAJ4"],
                "viral_cdr3b": ["CASSBB", "CASSA"],
                "viral_trbv": ["TRBV7-9", "TRBV5-5"],
                "viral_trbj": ["TRBJ2-7", "TRBJ1-6"],
                "best_cdr3b_edit_distance": [1, 0],
                "best_cdr3b_edit_similarity": [0.9, 1.0],
                "best_peptide_edit_similarity": [0.2, 0.0],
                "exact_cdr3b_reuse": [False, True],
                "paired_alpha_available": [True, True],
                "structure_ready": [True, True],
                "likely_public_cmv": [False, False],
            }
        ),
        boltz_run_summary=pd.DataFrame(
            {
                "candidate_id": ["candidate-modeled"],
                "boltz_status": ["succeeded"],
            }
        ),
    )

    assert list(queue.columns) == list(DENG_STRUCTURE_PRIORITY_COLUMNS)
    assert queue["candidate_id"].tolist() == ["candidate-ready", "candidate-modeled"]
    assert queue["structure_priority_rank"].tolist() == [1, 2]
    assert queue["priority_tier"].tolist() == ["ready_non_cmv", "already_modeled"]
    assert queue["beta_group_id"].tolist() == ["group-b", "group-a"]
    assert queue["ready_for_new_boltz"].tolist() == [True, False]


def test_build_deng_beta_driver_structure_queue_promotes_ready_drivers() -> None:
    queue = build_deng_beta_driver_structure_queue(
        structure_priority_queue=pd.DataFrame(
            {
                "candidate_id": ["candidate-modeled", "candidate-ready"],
                "structure_priority_rank": [1, 2],
                "structure_priority_score": [10, 6],
                "priority_tier": ["already_modeled", "ready_non_cmv"],
                "ready_for_new_boltz": [False, True],
                "already_boltz_modeled": [True, False],
                "beta_group_id": ["group-a", "group-b"],
                "epitope_id": ["RNF43-3", "TGFBR2-4"],
                "hla": ["HLA-A*02:01", "HLA-B*07:02"],
                "cdr3b": ["CASSA", "CASSB"],
                "trbv": ["TRBV5-5", "TRBV7-9"],
                "trbj": ["TRBJ1-6", "TRBJ2-7"],
                "sample_count": [9, 4],
            }
        ),
        beta_group_drivers=pd.DataFrame(
            {
                "beta_group_id": ["group-a", "group-a", "group-b"],
                "contrast": [
                    "Survivor_minus_Control",
                    "Previvor_minus_Control",
                    "Previvor_minus_Survivor",
                ],
                "observed_material_adjusted_diff": [0.1, -0.3, 0.2],
                "abs_observed_material_adjusted_diff": [0.1, 0.3, 0.2],
                "first_positive_sample_count": [1, 2, 3],
                "second_positive_sample_count": [0, 1, 1],
                "first_match_rows": [1, 3, 5],
                "second_match_rows": [0, 2, 1],
            }
        ),
        boltz_run_summary=pd.DataFrame(
            {
                "candidate_id": ["candidate-modeled"],
                "boltz_status": ["succeeded"],
            }
        ),
    )

    assert list(queue.columns) == list(DENG_BETA_DRIVER_STRUCTURE_QUEUE_COLUMNS)
    assert queue["candidate_id"].tolist() == ["candidate-ready", "candidate-modeled"]
    assert queue["driver_structure_rank"].tolist() == [1, 2]
    assert queue["driver_contrast"].tolist() == [
        "Previvor_minus_Survivor",
        "Previvor_minus_Control",
    ]
    assert queue["driver_abs_adjusted_diff"].tolist() == [0.2, 0.3]


def test_build_deng_beta_driver_alpha_rescue_queue_lists_missing_viral_alpha() -> None:
    queue = build_deng_beta_driver_alpha_rescue_queue(
        beta_driver_structure_queue=pd.DataFrame(
            {
                "candidate_id": ["blocked-candidate", "ready-candidate"],
                "driver_structure_rank": [2, 1],
                "driver_abs_adjusted_diff": [0.31, 0.42],
                "driver_observed_material_adjusted_diff": [-0.31, 0.42],
                "driver_contrast": [
                    "Previvor_minus_Control",
                    "Survivor_minus_Control",
                ],
                "epitope_id": ["RNF43-3", "MSH3"],
                "hla": ["HLA-A*02:01", "HLA-A*02:01"],
                "cdr3b": ["CASSLSGGGETQYF", "CASSQDLRDTQYF"],
                "trbv": ["TRBV7-3", "TRBV4-1"],
                "trbj": ["TRBJ2-5", "TRBJ2-3"],
                "viral_antigen_species": ["HTLV-1", "CMV"],
                "viral_epitope": ["LLFGYPVYV", "NLVPMVATV"],
                "viral_source_record": ["VDJDB:1", "VDJDB:2"],
                "sample_count": [3, 1],
                "structure_ready": [False, True],
                "already_boltz_modeled": [False, False],
            }
        ),
        sequence_requirements=pd.DataFrame(
            {
                "candidate_id": [
                    "blocked-candidate",
                    "blocked-candidate",
                    "ready-candidate",
                ],
                "sequence_target_id": [
                    "alpha-target",
                    "beta-target",
                    "ready-alpha-target",
                ],
                "target_context": ["viral", "viral", "viral"],
                "sequence_role": [
                    "tcr_alpha_variable",
                    "tcr_beta_variable",
                    "tcr_alpha_variable",
                ],
                "sequence_name": [
                    "HTLV-1 TCR alpha variable domain",
                    "HTLV-1 TCR beta variable domain",
                    "CMV TCR alpha variable domain",
                ],
            }
        ),
        sequence_fill_template=pd.DataFrame(
            {
                "sequence_target_id": ["alpha-target", "beta-target"],
                "fill_status": ["blocked_lookup_fields", "filled"],
                "missing_lookup_fields": ["CDR3; V gene; J gene", ""],
            }
        ),
    )

    assert list(queue.columns) == list(DENG_BETA_DRIVER_ALPHA_RESCUE_QUEUE_COLUMNS)
    assert queue["candidate_id"].tolist() == ["blocked-candidate"]
    assert queue["sequence_target_id"].tolist() == ["alpha-target"]
    assert queue["sequence_name"].tolist() == [
        "HTLV-1 TCR alpha variable domain",
    ]
    assert queue["missing_lookup_fields"].tolist() == ["CDR3; V gene; J gene"]


def test_build_deng_beta_driver_alpha_source_audit_counts_paired_source_records() -> None:
    audit = build_deng_beta_driver_alpha_source_audit(
        alpha_rescue_queue=pd.DataFrame(
            {
                "alpha_rescue_rank": [1, 2],
                "candidate_id": ["candidate-a", "candidate-b"],
                "sequence_target_id": ["alpha-target-a", "alpha-target-b"],
                "viral_source_record": ["VDJDB:1", "VDJDB:4"],
            }
        ),
        viral_tcrs=pd.DataFrame(
            {
                "source_record": ["VDJDB:1", "VDJDB:2", "VDJDB:3", "VDJDB:4"],
                "reference": ["PMID:1", "PMID:1", "PMID:1", "PMID:2"],
                "epitope": ["LLFGYPVYV", "LLFGYPVYV", "NLVPMVATV", "YVLDHLIVV"],
                "antigen_species": ["HTLV-1", "HTLV-1", "CMV", "EBV"],
                "cdr3a": ["", "CAVS", "CAVA", ""],
                "trav": ["", "TRAV1-2", "TRAV3", ""],
                "traj": ["", "TRAJ1", "TRAJ2", ""],
                "cdr3b": ["CASSA", "CASSB", "CASSC", "CASSD"],
                "trbv": ["TRBV5-5", "TRBV6-1", "TRBV7-2", "TRBV7-3"],
                "trbj": ["TRBJ2-1", "TRBJ2-2", "TRBJ2-3", "TRBJ2-4"],
            }
        ),
    )

    assert list(audit.columns) == list(DENG_BETA_DRIVER_ALPHA_SOURCE_AUDIT_COLUMNS)
    assert audit["candidate_id"].tolist() == ["candidate-a", "candidate-b"]
    assert audit["source_epitope_records"].tolist() == [2, 1]
    assert audit["source_epitope_paired_alpha_records"].tolist() == [1, 0]
    assert audit["same_beta_paired_alpha_records"].tolist() == [0, 0]
    assert audit["exact_record_has_paired_alpha"].tolist() == [False, False]
    assert audit["rescue_status"].tolist() == [
        "same_epitope_only",
        "beta_only_source_epitope",
    ]


def _deng_hla_matches() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["P1", "C1", "S1", "S2"],
            "input_material": ["Blood", "PBMCs", "Blood", "PBMCs"],
            "cohort_status": ["Previvor", "Control", "Survivor", "Survivor"],
            "cdr3b": ["CASSA", "CASSB", "CASSC", "CASSD"],
            "trbv": ["TRBV5-5", "TRBV5-5", "TRBV7-2", "TRBV7-2"],
            "trbj": ["TRBJ1-6", "TRBJ1-6", "TRBJ2-7", "TRBJ2-7"],
            "templates": [2, 3, 5, 7],
            "seq_reads": [20, 30, 50, 70],
            "beta_group_id": ["group-a", "group-b", "group-c", "group-d"],
            "epitope_id": ["RNF43-3", "RNF43-3", "MSH3", "MSH3"],
            "hla": ["HLA-A*02:01", "HLA-A*02:01", "HLA-B*07:02", "HLA-B*07:02"],
            "donor_has_hla": [True, True, True, False],
            "has_viral_neighbor": [True, False, True, True],
            "has_exact_viral_cdr3b_reuse": [True, False, False, False],
            "hla_a_1": ["A*02:01", "A*02:01", "A*01:01", "A*03:01"],
            "hla_a_2": ["A*03:01", "A*03:01", "A*02:01", "A*11:01"],
            "hla_b_1": ["B*08:01", "B*08:01", "B*07:02", "B*08:01"],
            "hla_b_2": ["B*15:01", "B*15:01", "B*15:01", "B*15:01"],
        }
    )


def _deng_specificity_burden() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["P1", "S1"],
            "cohort_status": ["Previvor", "Survivor"],
            "input_material": ["Blood", "PBMCs"],
            "productive_beta_rows": [100, 120],
            "productive_templates": [150, 180],
            "hla_a_1": ["A*02:01", "A*01:01"],
            "hla_a_2": ["A*03:01", "A*03:01"],
            "hla_b_1": ["B*08:01", "B*07:02"],
            "hla_b_2": ["B*15:01", "B*15:01"],
        }
    )


def _deng_specificity_beta_groups() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "beta_group_id": ["group-a", "group-c"],
            "epitope_id": ["RNF43-3", "MSH3"],
            "hla": ["HLA-A*02:01", "HLA-B*07:02"],
            "cdr3b": ["CASSA", "CASSC"],
            "trbv": ["TRBV5-5", "TRBV7-2"],
            "trbj": ["TRBJ1-6", "TRBJ2-7"],
            "has_viral_neighbor": [True, True],
            "has_exact_viral_cdr3b_reuse": [True, False],
            "boltz_succeeded_candidate_count": [1, 0],
        }
    )


def _deng_specificity_sample_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["C1", "P1", "S1", "C2", "P2", "S2"],
            "cohort_status": [
                "Control",
                "Previvor",
                "Survivor",
                "Control",
                "Previvor",
                "Survivor",
            ],
            "input_material": ["Blood", "Blood", "Blood", "PBMCs", "PBMCs", "PBMCs"],
            "rarefied_viral_neighbor_beta_groups": [0.0, 1.0, 2.0, 0.0, 3.0, 1.0],
            "viral_neighbor_beta_groups": [0, 1, 2, 0, 4, 1],
            "viral_neighbor_epitopes": [0, 1, 1, 0, 2, 1],
        }
    )


def _deng_specificity_diversity_profile() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["C1", "C1", "C1", "P1", "P1", "P1", "S1", "S1", "S1"],
            "cohort_status": ["Control"] * 3
            + ["Previvor"] * 3
            + ["Survivor"] * 3,
            "input_material": ["Blood"] * 9,
            "productive_beta_rows": [100] * 9,
            "productive_templates": [120] * 9,
            "rarefaction_depth": [80] * 9,
            "rarefied_viral_neighbor_match_probability": [
                0.0,
                0.0,
                0.0,
                0.2,
                0.2,
                0.0,
                0.0,
                0.4,
                0.0,
            ],
        }
    )


def _deng_specificity_diversity() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["C1", "P1", "S1", "C2", "P2", "S2"],
            "cohort_status": [
                "Control",
                "Previvor",
                "Survivor",
                "Control",
                "Previvor",
                "Survivor",
            ],
            "input_material": ["Blood", "Blood", "Blood", "PBMCs", "PBMCs", "PBMCs"],
            "viral_neighbor_signal_sum": [0.0, 0.4, 0.2, 0.0, 0.8, 0.6],
            "viral_neighbor_profile_effective_beta_groups": [
                0.0,
                2.0,
                1.0,
                0.0,
                3.0,
                2.0,
            ],
            "viral_neighbor_profile_evenness": [0.0, 1.0, 1.0, 0.0, 0.8, 0.7],
            "viral_neighbor_top_beta_group_share": [0.0, 0.5, 1.0, 0.0, 0.4, 0.6],
        }
    )


def _deng_specificity_cluster_profile() -> pd.DataFrame:
    samples = {
        "C1": ("Control", "Blood", [0.0, 0.0, 0.0]),
        "P1": ("Previvor", "Blood", [0.4, 0.0, 0.0]),
        "S1": ("Survivor", "PBMCs", [0.3, 0.1, 0.0]),
        "P2": ("Previvor", "PBMCs", [0.0, 0.0, 0.5]),
    }
    beta_groups = [
        ("group-a", "RNF43-3", "HLA-A*02:01"),
        ("group-b", "MSH3", "HLA-B*07:02"),
        ("group-c", "TGFBR2-4", "HLA-B*07:02"),
    ]

    return pd.DataFrame(
        [
            {
                "sample_id": sample_id,
                "cohort_status": status,
                "input_material": material,
                "productive_beta_rows": 100,
                "productive_templates": 120,
                "rarefaction_depth": 80,
                "beta_group_id": beta_group_id,
                "epitope_id": epitope_id,
                "hla": hla,
                "rarefied_viral_neighbor_match_probability": scores[index],
            }
            for sample_id, (status, material, scores) in samples.items()
            for index, (beta_group_id, epitope_id, hla) in enumerate(beta_groups)
        ]
    )


def _deng_specificity_epitope_status_matrix() -> pd.DataFrame:
    base = _deng_specificity_sample_summary()
    rnf43 = base.assign(
        epitope_id="RNF43-3",
        hla="HLA-A*02:01",
        donor_has_hla=True,
    )
    msh3 = base.assign(
        epitope_id="MSH3",
        hla="HLA-B*07:02",
        donor_has_hla=[
            False,
            True,
            True,
            False,
            True,
            True,
        ],
    )
    return pd.concat([rnf43, msh3], ignore_index=True)


def _deng_specificity_beta_group_driver_matrix() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["C1", "P1", "S1", "C1", "P1", "S1"],
            "cohort_status": [
                "Control",
                "Previvor",
                "Survivor",
                "Control",
                "Previvor",
                "Survivor",
            ],
            "input_material": ["Blood"] * 6,
            "beta_group_id": ["group-a", "group-a", "group-a", "group-b", "group-b", "group-b"],
            "epitope_id": ["RNF43-3", "RNF43-3", "RNF43-3", "MSH3", "MSH3", "MSH3"],
            "hla": ["HLA-A*02:01", "HLA-A*02:01", "HLA-A*02:01"]
            + ["HLA-B*07:02"] * 3,
            "cdr3b": ["CASSA", "CASSA", "CASSA", "CASSB", "CASSB", "CASSB"],
            "trbv": ["TRBV5-5", "TRBV5-5", "TRBV5-5", "TRBV7-2", "TRBV7-2", "TRBV7-2"],
            "trbj": ["TRBJ1-6", "TRBJ1-6", "TRBJ1-6", "TRBJ2-7", "TRBJ2-7", "TRBJ2-7"],
            "donor_has_hla": [True, True, True, True, True, True],
            "has_viral_neighbor": [True, True, True, True, True, True],
            "viral_neighbor_match_rows": [0, 1, 0, 1, 0, 0],
            "rarefied_viral_neighbor_match_probability": [0.0, 1.0, 0.0, 0.5, 0.0, 0.0],
        }
    )
