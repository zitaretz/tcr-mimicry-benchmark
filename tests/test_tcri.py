import io
import json
import tarfile
from pathlib import Path

import pandas as pd

from tcrmimicry.tcri import (
    TCRI_ARCHIVE_FILE_COLUMNS,
    TCRI_FIGURE4_CLONOTYPE_COLUMNS,
    TCRI_NSCLC_CANDIDATE_FILE_COLUMNS,
    TCRI_ZENODO_FILE_COLUMNS,
    build_tcri_archive_inventory,
    build_tcri_nsclc_candidate_files,
    build_tcri_zenodo_file_manifest,
    extract_tcri_figure4_clonotypes,
    extract_tcri_figure4_clonotypes_from_archive,
)


def test_build_tcri_zenodo_file_manifest_parses_record_files() -> None:
    manifest = build_tcri_zenodo_file_manifest(
        {
            "id": 21723747,
            "metadata": {"doi": "10.5281/zenodo.21723747"},
            "files": [
                {
                    "key": "tcri_deposit.tar.gz",
                    "size": 1_400_000_000,
                    "checksum": "md5:abc",
                    "links": {"self": "https://example.org/tcri_deposit.tar.gz"},
                },
                {
                    "key": "README.md",
                    "size": 327,
                    "checksum": "md5:def",
                    "links": {"self": "https://example.org/README.md"},
                },
            ],
        }
    )

    assert list(manifest.columns) == list(TCRI_ZENODO_FILE_COLUMNS)
    assert manifest["file_name"].tolist() == ["README.md", "tcri_deposit.tar.gz"]
    assert manifest["doi"].tolist() == [
        "10.5281/zenodo.21723747",
        "10.5281/zenodo.21723747",
    ]


def test_tcri_archive_inventory_ranks_nsclc_candidate_members(tmp_path: Path) -> None:
    archive = tmp_path / "tcri_deposit.tar.gz"
    _write_tarball(
        archive,
        {
            "tcri/data/h5ads/caushi_gse176022.h5ad": b"a",
            "tcri/figure4/mana_vira_annotations.tsv": b"b",
            "tcri/figure_4/figure_4.ipynb": b"nb",
            "tcri/data/h5ads/._caushi_gse176022.h5ad": b"sidecar",
            "tcri/models/liu_model.pkl": b"c",
        },
    )

    inventory = build_tcri_archive_inventory(archive)
    candidates = build_tcri_nsclc_candidate_files(inventory)

    assert list(inventory.columns) == list(TCRI_ARCHIVE_FILE_COLUMNS)
    assert inventory.loc[0, "member_name"] == "caushi_gse176022.h5ad"
    assert inventory.loc[0, "gse176022_hint"]
    assert inventory.loc[0, "caushi_hint"]
    assert inventory.loc[0, "h5ad_hint"]

    assert list(candidates.columns) == list(TCRI_NSCLC_CANDIDATE_FILE_COLUMNS)
    assert candidates["member_name"].tolist() == [
        "caushi_gse176022.h5ad",
        "mana_vira_annotations.tsv",
        "figure_4.ipynb",
    ]
    assert candidates["priority_rank"].tolist() == [1, 2, 3]


def test_tcri_nsclc_candidate_files_handles_empty_inputs() -> None:
    candidates = build_tcri_nsclc_candidate_files(pd.DataFrame())

    assert list(candidates.columns) == list(TCRI_NSCLC_CANDIDATE_FILE_COLUMNS)
    assert candidates.empty


def test_extract_tcri_figure4_clonotypes_parses_embedded_trb_table() -> None:
    notebook = {
        "cells": [
            {
                "cell_type": "code",
                "source": [
                    'trb = """MD01-004\tCASSLPGTPYEQYF\tMANA\n',
                    'MD01-004\tCASSFGGNEQFF\tViral (Influenza)""".splitlines()\n',
                ],
            }
        ]
    }

    clonotypes = extract_tcri_figure4_clonotypes(notebook)

    assert list(clonotypes.columns) == list(TCRI_FIGURE4_CLONOTYPE_COLUMNS)
    assert clonotypes.to_dict("records") == [
        {
            "source_member": "",
            "row_id": 1,
            "patient_id": "MD01-004",
            "cdr3_beta": "CASSLPGTPYEQYF",
            "specificity": "MANA",
            "specificity_group": "MANA",
        },
        {
            "source_member": "",
            "row_id": 2,
            "patient_id": "MD01-004",
            "cdr3_beta": "CASSFGGNEQFF",
            "specificity": "Viral (Influenza)",
            "specificity_group": "Viral",
        },
    ]


def test_extract_tcri_figure4_clonotypes_from_archive_reads_figure4_member(
    tmp_path: Path,
) -> None:
    archive = tmp_path / "tcri_deposit.tar.gz"
    _write_tarball(
        archive,
        {
            "tcri_deposit/figure_4/figure_4.ipynb": json.dumps(
                {
                    "cells": [
                        {
                            "cell_type": "code",
                            "source": [
                                'trb = """MD01-004\tCASSLPGTPYEQYF\tMANA',
                                '""".splitlines()\n',
                            ],
                        }
                    ]
                }
            ).encode(),
        },
    )

    clonotypes = extract_tcri_figure4_clonotypes_from_archive(archive)

    assert clonotypes["source_member"].tolist() == [
        "tcri_deposit/figure_4/figure_4.ipynb"
    ]
    assert clonotypes["cdr3_beta"].tolist() == ["CASSLPGTPYEQYF"]


def _write_tarball(archive: Path, members: dict[str, bytes]) -> None:
    with tarfile.open(archive, "w:gz") as handle:
        for name, content in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(content)
            handle.addfile(info, fileobj=io.BytesIO(content))
