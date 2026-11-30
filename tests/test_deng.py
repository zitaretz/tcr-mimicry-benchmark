from __future__ import annotations

import zipfile
from pathlib import Path

import pandas as pd

from tcrmimicry.deng import (
    DENG_ARCHIVE_FILE_COLUMNS,
    DENG_SAMPLE_COLUMNS,
    DENG_TCR_BETA_COLUMNS,
    build_archive_file_inventory,
    build_sample_inventory,
    build_zenodo_file_manifest,
    normalize_adaptive_tcr_gene,
    normalize_archive_member,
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
    assert inventory["archive_member"].tolist() == [
        "AB-TCR_ALL_277_samples/P_ABDL85.tsv"
    ]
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

        normalized = normalize_archive_member(
            archive, "AB-TCR_ALL_277_samples/S_ABDL121.tsv"
        )

    assert normalized["sample_id"].tolist() == ["S_ABDL121"]
    assert normalized["cdr3b"].tolist() == ["CASSLEMGRNSPLHF"]
    assert normalized["trbv"].tolist() == ["TRBV5-5"]


def test_normalize_adaptive_tcr_gene_removes_adaptive_leading_zeros() -> None:
    assert normalize_adaptive_tcr_gene("TCRBV05-05") == "TRBV5-5"
    assert normalize_adaptive_tcr_gene("TCRBJ02-07") == "TRBJ2-7"
