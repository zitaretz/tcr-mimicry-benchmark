import io
import json
import tarfile
from pathlib import Path

import pandas as pd

from tcrmimicry.tcri import (
    TCRI_ALL_CELL_CLONE_COLUMNS,
    TCRI_ALL_CELL_PREPOST_DELTA_COLUMNS,
    TCRI_ALL_CELL_PREPOST_RESPONSE_SUMMARY_COLUMNS,
    TCRI_ALL_CELL_PUBLIC_VIRAL_OVERLAY_COLUMNS,
    TCRI_ALL_CELL_PUBLIC_VIRAL_SUMMARY_COLUMNS,
    TCRI_ALL_CELL_RAREFIED_PREPOST_DELTA_COLUMNS,
    TCRI_ALL_CELL_RAREFIED_PREPOST_RESPONSE_COLUMNS,
    TCRI_ALL_CELL_RAREFIED_SUMMARY_COLUMNS,
    TCRI_ANTIGEN_CELL_TYPE_COMPOSITION_COLUMNS,
    TCRI_ANTIGEN_CELL_TYPE_RESPONSE_SUMMARY_COLUMNS,
    TCRI_ARCHIVE_FILE_COLUMNS,
    TCRI_FIGURE4_CELL_CONTEXT_COLUMNS,
    TCRI_FIGURE4_CLONOTYPE_COLUMNS,
    TCRI_FIGURE4_PATIENT_SUMMARY_COLUMNS,
    TCRI_MANA_VIRAL_DISTANCE_COLUMNS,
    TCRI_MANA_VIRAL_DISTANCE_NULL_COLUMNS,
    TCRI_MANA_VIRAL_DISTANCE_NULL_SUMMARY_COLUMNS,
    TCRI_MANA_VIRAL_PATIENT_SUMMARY_COLUMNS,
    TCRI_NSCLC_CANDIDATE_FILE_COLUMNS,
    TCRI_PUBLIC_VIRAL_DIVERSITY_COLUMNS,
    TCRI_PUBLIC_VIRAL_OVERLAY_COLUMNS,
    TCRI_ZENODO_FILE_COLUMNS,
    build_tcri_all_cell_clones,
    build_tcri_all_cell_prepost_deltas,
    build_tcri_all_cell_public_viral_overlay,
    build_tcri_all_cell_public_viral_summary,
    build_tcri_all_cell_rarefied_prepost_deltas,
    build_tcri_all_cell_rarefied_summary,
    build_tcri_antigen_cell_type_composition,
    build_tcri_antigen_cell_type_response_summary,
    build_tcri_archive_inventory,
    build_tcri_figure4_cell_context,
    build_tcri_figure4_patient_summary,
    build_tcri_mana_viral_distance_null,
    build_tcri_mana_viral_distance_null_summary,
    build_tcri_mana_viral_distances,
    build_tcri_mana_viral_patient_summary,
    build_tcri_nsclc_candidate_files,
    build_tcri_public_viral_diversity,
    build_tcri_public_viral_overlay,
    build_tcri_zenodo_file_manifest,
    extract_tcri_figure4_clonotypes,
    extract_tcri_figure4_clonotypes_from_archive,
    summarize_tcri_all_cell_prepost_response,
    summarize_tcri_all_cell_rarefied_prepost_response,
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


def test_build_tcri_figure4_cell_context_joins_by_patient_beta() -> None:
    figure4 = pd.DataFrame(
        [
            {
                "source_member": "figure_4.ipynb",
                "row_id": 1,
                "patient_id": "MD01-004",
                "cdr3_beta": "CASSLPGTPYEQYF",
                "specificity": "MANA",
                "specificity_group": "MANA",
            },
            {
                "source_member": "figure_4.ipynb",
                "row_id": 2,
                "patient_id": "MD01-005",
                "cdr3_beta": "CASSFGGNEQFF",
                "specificity": "Viral (Influenza)",
                "specificity_group": "Viral",
            },
        ]
    )
    obs = pd.DataFrame(
        [
            {
                "patient_ID": "MD01-004",
                "TRB_aa_1": "CASSLPGTPYEQYF",
                "response": "NR",
                "relapse": "N",
                "specificity": "MANA",
                "response_specific": "MANA-NR",
                "CellType": "TRM1",
                "TCRType": "pTRC",
                "MANAscoreType": "MANAscorehi",
                "MANAscore": 0.4,
                "clone_size": 3,
                "trb_unique": "CASSLPGTPYEQYF_MD01-004",
                "tissue": "tumor",
                "tissue_type": "tumor",
                "sample": "sample-a",
            },
            {
                "patient_ID": "MD01-999",
                "TRB_aa_1": "CASSLPGTPYEQYF",
                "response": "R",
                "relapse": "N",
            },
        ],
        index=["cell-a", "cell-b"],
    )

    context = build_tcri_figure4_cell_context(figure4, obs)

    assert list(context.columns) == list(TCRI_FIGURE4_CELL_CONTEXT_COLUMNS)
    assert context.to_dict("records") == [
        {
            "source_member": "figure_4.ipynb",
            "figure4_row_id": 1,
            "patient_id": "MD01-004",
            "response": "NR",
            "relapse": "N",
            "cdr3_beta": "CASSLPGTPYEQYF",
            "figure4_specificity": "MANA",
            "figure4_specificity_group": "MANA",
            "h5ad_specificity": "MANA",
            "h5ad_response_specific": "MANA-NR",
            "cell_id": "cell-a",
            "cell_type": "TRM1",
            "tcr_type": "pTRC",
            "mana_score_type": "MANAscorehi",
            "mana_score": 0.4,
            "clone_size": 3,
            "trb_unique": "CASSLPGTPYEQYF_MD01-004",
            "tissue": "tumor",
            "tissue_type": "tumor",
            "sample": "sample-a",
        }
    ]


def test_build_tcri_figure4_patient_summary_counts_matched_rows_and_cells() -> None:
    figure4 = pd.DataFrame(
        [
            {
                "row_id": 1,
                "patient_id": "MD01-004",
                "cdr3_beta": "CASSLPGTPYEQYF",
                "specificity": "MANA",
                "specificity_group": "MANA",
            },
            {
                "row_id": 2,
                "patient_id": "MD01-004",
                "cdr3_beta": "CASSFGGNEQFF",
                "specificity": "Viral (Influenza)",
                "specificity_group": "Viral",
            },
            {
                "row_id": 3,
                "patient_id": "MD01-005",
                "cdr3_beta": "CASSMISS",
                "specificity": "MANA",
                "specificity_group": "MANA",
            },
        ]
    )
    cell_context = pd.DataFrame(
        [
            {
                "figure4_row_id": 1,
                "patient_id": "MD01-004",
                "response": "NR",
                "relapse": "N",
                "figure4_specificity_group": "MANA",
            },
            {
                "figure4_row_id": 1,
                "patient_id": "MD01-004",
                "response": "NR",
                "relapse": "N",
                "figure4_specificity_group": "MANA",
            },
            {
                "figure4_row_id": 2,
                "patient_id": "MD01-004",
                "response": "NR",
                "relapse": "N",
                "figure4_specificity_group": "Viral",
            },
        ]
    )

    summary = build_tcri_figure4_patient_summary(figure4, cell_context)

    assert list(summary.columns) == list(TCRI_FIGURE4_PATIENT_SUMMARY_COLUMNS)
    assert summary.to_dict("records") == [
        {
            "patient_id": "MD01-004",
            "response": "NR",
            "relapse": "N",
            "figure4_rows": 2,
            "figure4_mana_rows": 1,
            "figure4_viral_rows": 1,
            "matched_figure4_rows": 2,
            "matched_mana_rows": 1,
            "matched_viral_rows": 1,
            "matched_cells": 3,
            "matched_mana_cells": 2,
            "matched_viral_cells": 1,
            "matched_fraction": 1.0,
        },
        {
            "patient_id": "MD01-005",
            "response": "",
            "relapse": "",
            "figure4_rows": 1,
            "figure4_mana_rows": 1,
            "figure4_viral_rows": 0,
            "matched_figure4_rows": 0,
            "matched_mana_rows": 0,
            "matched_viral_rows": 0,
            "matched_cells": 0,
            "matched_mana_cells": 0,
            "matched_viral_cells": 0,
            "matched_fraction": 0.0,
        },
    ]


def test_build_tcri_antigen_cell_type_composition_clone_normalizes_cells() -> None:
    cell_context = pd.DataFrame(
        [
            _tcri_cell(1, "cell-a", "TRM1"),
            _tcri_cell(1, "cell-b", "TRM1"),
            _tcri_cell(1, "cell-c", "TRM1"),
            _tcri_cell(1, "cell-d", "Effector1"),
            _tcri_cell(2, "cell-e", "Effector1"),
        ]
    )

    composition = build_tcri_antigen_cell_type_composition(cell_context)

    assert list(composition.columns) == list(TCRI_ANTIGEN_CELL_TYPE_COMPOSITION_COLUMNS)
    assert composition.to_dict("records") == [
        {
            "patient_id": "MD01-005",
            "response": "R",
            "relapse": "N",
            "specificity_group": "MANA",
            "cell_type": "Effector1",
            "cell_count": 2,
            "total_cell_count": 5,
            "cell_fraction": 0.4,
            "clone_count": 2,
            "total_clone_count": 2,
            "clone_fraction": 1.0,
            "clone_normalized_fraction": 0.625,
        },
        {
            "patient_id": "MD01-005",
            "response": "R",
            "relapse": "N",
            "specificity_group": "MANA",
            "cell_type": "TRM1",
            "cell_count": 3,
            "total_cell_count": 5,
            "cell_fraction": 0.6,
            "clone_count": 1,
            "total_clone_count": 2,
            "clone_fraction": 0.5,
            "clone_normalized_fraction": 0.375,
        },
    ]


def test_build_tcri_antigen_cell_type_response_summary_averages_patients() -> None:
    composition = pd.DataFrame(
        [
            {
                "patient_id": "MD01-004",
                "response": "NR",
                "specificity_group": "MANA",
                "cell_type": "TRM1",
                "cell_count": 3,
                "clone_count": 1,
                "cell_fraction": 0.6,
                "clone_normalized_fraction": 0.375,
            },
            {
                "patient_id": "MD01-005",
                "response": "NR",
                "specificity_group": "MANA",
                "cell_type": "TRM1",
                "cell_count": 1,
                "clone_count": 1,
                "cell_fraction": 0.2,
                "clone_normalized_fraction": 0.125,
            },
        ]
    )

    summary = build_tcri_antigen_cell_type_response_summary(composition)

    assert list(summary.columns) == list(
        TCRI_ANTIGEN_CELL_TYPE_RESPONSE_SUMMARY_COLUMNS
    )
    assert summary.to_dict("records") == [
        {
            "response": "NR",
            "specificity_group": "MANA",
            "cell_type": "TRM1",
            "patient_count": 2,
            "cell_count": 4,
            "clone_count": 2,
            "mean_cell_fraction": 0.4,
            "mean_clone_normalized_fraction": 0.25,
        }
    ]


def test_build_tcri_mana_viral_distances_finds_nearest_same_patient_viral() -> None:
    distances = build_tcri_mana_viral_distances(_tcri_cell_context_for_distances())

    assert list(distances.columns) == list(TCRI_MANA_VIRAL_DISTANCE_COLUMNS)
    assert distances.to_dict("records") == [
        {
            "patient_id": "MD01-004",
            "response": "NR",
            "relapse": "N",
            "mana_figure4_row_id": 1,
            "mana_cdr3_beta": "CASSAAAA",
            "mana_cell_count": 2,
            "has_viral_comparator": True,
            "viral_figure4_row_id": 2,
            "viral_cdr3_beta": "CASSAAAT",
            "viral_specificity": "Viral (Influenza)",
            "viral_cell_count": 2,
            "cdr3b_edit_distance": 1,
            "cdr3b_edit_similarity": 0.875,
        },
        {
            "patient_id": "MD01-005",
            "response": "R",
            "relapse": "N",
            "mana_figure4_row_id": 4,
            "mana_cdr3_beta": "CASSCCCC",
            "mana_cell_count": 1,
            "has_viral_comparator": False,
            "viral_figure4_row_id": "",
            "viral_cdr3_beta": "",
            "viral_specificity": "",
            "viral_cell_count": "",
            "cdr3b_edit_distance": "",
            "cdr3b_edit_similarity": "",
        },
    ]


def test_build_tcri_mana_viral_patient_summary_counts_near_rows() -> None:
    summary = build_tcri_mana_viral_patient_summary(
        patient_summary=pd.DataFrame(
            [
                {
                    "patient_id": "MD01-004",
                    "response": "NR",
                    "relapse": "N",
                    "matched_mana_rows": 2,
                    "matched_viral_rows": 3,
                },
                {
                    "patient_id": "MD01-005",
                    "response": "R",
                    "relapse": "N",
                    "matched_mana_rows": 1,
                    "matched_viral_rows": 0,
                },
            ]
        ),
        distances=pd.DataFrame(
            [
                {
                    "patient_id": "MD01-004",
                    "cdr3b_edit_distance": 0,
                },
                {
                    "patient_id": "MD01-004",
                    "cdr3b_edit_distance": 3,
                },
            ]
        ),
    )

    assert list(summary.columns) == list(TCRI_MANA_VIRAL_PATIENT_SUMMARY_COLUMNS)
    assert summary.to_dict("records") == [
        {
            "patient_id": "MD01-004",
            "response": "NR",
            "relapse": "N",
            "matched_mana_rows": 2,
            "matched_viral_rows": 3,
            "mana_rows_with_viral_comparator": 2,
            "exact_beta_matches": 1,
            "near_beta_matches": 1,
            "min_nearest_cdr3b_edit_distance": 0,
            "median_nearest_cdr3b_edit_distance": 1.5,
            "mean_nearest_cdr3b_edit_distance": 1.5,
            "fraction_mana_nearest_le2": 0.5,
        },
        {
            "patient_id": "MD01-005",
            "response": "R",
            "relapse": "N",
            "matched_mana_rows": 1,
            "matched_viral_rows": 0,
            "mana_rows_with_viral_comparator": 0,
            "exact_beta_matches": 0,
            "near_beta_matches": 0,
            "min_nearest_cdr3b_edit_distance": "",
            "median_nearest_cdr3b_edit_distance": "",
            "mean_nearest_cdr3b_edit_distance": "",
            "fraction_mana_nearest_le2": 0.0,
        },
    ]


def test_build_tcri_mana_viral_distance_null_draws_other_patient_viral() -> None:
    distance_null = build_tcri_mana_viral_distance_null(
        _tcri_cell_context_for_distances(),
        iterations=3,
        random_seed=1,
    )

    assert list(distance_null.columns) == list(TCRI_MANA_VIRAL_DISTANCE_NULL_COLUMNS)
    assert distance_null["sampled_mana_rows"].tolist() == [1, 1, 1]
    assert distance_null["min_nearest_cdr3b_edit_distance"].tolist() == [3, 3, 3]
    assert distance_null["median_nearest_cdr3b_edit_distance"].tolist() == [3.0, 3.0, 3.0]
    assert distance_null["mean_nearest_cdr3b_edit_distance"].tolist() == [3.0, 3.0, 3.0]
    assert distance_null["fraction_mana_nearest_le2"].tolist() == [0.0, 0.0, 0.0]


def test_build_tcri_mana_viral_distance_null_summary_compares_observed_to_null() -> None:
    summary = build_tcri_mana_viral_distance_null_summary(
        distances=pd.DataFrame([{"cdr3b_edit_distance": 1}]),
        distance_null=pd.DataFrame(
            {
                "iteration": [0, 1, 2],
                "sampled_mana_rows": [1, 1, 1],
                "min_nearest_cdr3b_edit_distance": [3, 3, 3],
                "median_nearest_cdr3b_edit_distance": [3.0, 3.0, 3.0],
                "mean_nearest_cdr3b_edit_distance": [3.0, 3.0, 3.0],
                "fraction_mana_nearest_le2": [0.0, 0.0, 0.0],
            }
        ),
    )

    assert list(summary.columns) == list(
        TCRI_MANA_VIRAL_DISTANCE_NULL_SUMMARY_COLUMNS
    )

    mean = summary.loc[
        summary["metric"].eq("mean_nearest_cdr3b_edit_distance")
    ].iloc[0]
    assert mean["observed"] == 1.0
    assert mean["null_median"] == 3.0
    assert mean["null_p05"] == 3.0
    assert mean["null_p95"] == 3.0
    assert mean["p_null_lte_observed"] == 0.0
    assert mean["p_null_gte_observed"] == 1.0


def test_build_tcri_public_viral_overlay_marks_exact_near_and_absent() -> None:
    overlay = build_tcri_public_viral_overlay(
        pd.DataFrame(
            [
                _tcri_context_row(1, "MD01-004", "R", "MANA", "CASSAAAA", "cell-1"),
                _tcri_context_row(1, "MD01-004", "R", "MANA", "CASSAAAA", "cell-2"),
                _tcri_context_row(
                    2,
                    "MD01-004",
                    "R",
                    "Viral",
                    "CASSCCCC",
                    "cell-3",
                    specificity="Viral (CMV)",
                ),
            ]
        ),
        pd.DataFrame(
            [
                _viral_tcr("vdjdb:exact-low", "CASSAAAA", vdjdb_score=0),
                _viral_tcr("vdjdb:exact-high", "CASSAAAA", vdjdb_score=3),
                _viral_tcr("vdjdb:near", "CASSAAAT", antigen_species="EBV"),
                _viral_tcr("vdjdb:far", "CASSGGGG"),
            ]
        ),
        max_cdr3b_edit_distance=1,
    )

    assert list(overlay.columns) == list(TCRI_PUBLIC_VIRAL_OVERLAY_COLUMNS)

    mana = overlay.set_index("figure4_row_id").loc[1]
    assert mana["public_viral_beta_neighbor_count"] == 2
    assert mana["nearest_cdr3b_edit_distance"] == 0
    assert mana["best_cdr3b_edit_similarity"] == 1.0
    assert mana["viral_neighbor_status"] == "exact"
    assert mana["best_viral_source_record"] == "vdjdb:exact-high"
    assert mana["best_viral_hla_annotated"]

    viral = overlay.set_index("figure4_row_id").loc[2]
    assert viral["public_viral_beta_neighbor_count"] == 0
    assert viral["viral_neighbor_status"] == "none"
    assert viral["nearest_cdr3b_edit_distance"] == ""


def test_build_tcri_public_viral_diversity_weights_exact_hla_reuse_by_cells() -> None:
    diversity = build_tcri_public_viral_diversity(
        pd.DataFrame(
            {
                "patient_id": ["MD01-004", "MD01-004", "MD01-004", "MD043-011"],
                "response": ["NR", "NR", "NR", "R"],
                "relapse": ["N", "N", "N", "Y"],
                "figure4_specificity_group": ["MANA", "MANA", "MANA", "MANA"],
                "cell_count": [4, 1, 5, 7],
                "viral_neighbor_status": ["exact", "exact", "near", "none"],
                "best_viral_hla_annotated": [True, "true", False, False],
            }
        )
    )

    assert list(diversity.columns) == list(TCRI_PUBLIC_VIRAL_DIVERSITY_COLUMNS)

    md01 = diversity.loc[diversity["patient_id"].eq("MD01-004")].iloc[0]
    assert md01["total_beta_chains"] == 3
    assert md01["total_cells"] == 10
    assert md01["exact_hla_annotated_beta_chains"] == 2
    assert md01["exact_hla_annotated_cells"] == 5
    assert md01["exact_hla_annotated_cell_fraction"] == 0.5
    assert round(md01["exact_hla_annotated_effective_beta_chains"], 3) == 1.649
    assert md01["exact_hla_annotated_top_cell_fraction"] == 0.8

    md043 = diversity.loc[diversity["patient_id"].eq("MD043-011")].iloc[0]
    assert md043["exact_hla_annotated_cells"] == 0
    assert md043["exact_hla_annotated_effective_beta_chains"] == 0.0


def test_build_tcri_all_cell_clones_counts_every_measured_beta() -> None:
    clones = build_tcri_all_cell_clones(
        pd.DataFrame(
            {
                "patient": ["P1", "P1", "P1", "P2", "P2", ""],
                "response": ["R", "R", "R", "NR", "NR", "R"],
                "treatment": ["pre", "pre", "post", "pre", "post", "pre"],
                "trb": ["CASSA", "CASSA", "CASSB", "CASSC", "", "CASSD"],
            }
        ),
        dataset_id="yost",
    )

    assert list(clones.columns) == list(TCRI_ALL_CELL_CLONE_COLUMNS)
    assert clones.to_dict("records") == [
        {
            "dataset_id": "yost",
            "patient_id": "P1",
            "response": "R",
            "treatment": "post",
            "cdr3_beta": "CASSB",
            "cell_count": 1,
        },
        {
            "dataset_id": "yost",
            "patient_id": "P1",
            "response": "R",
            "treatment": "pre",
            "cdr3_beta": "CASSA",
            "cell_count": 2,
        },
        {
            "dataset_id": "yost",
            "patient_id": "P2",
            "response": "NR",
            "treatment": "pre",
            "cdr3_beta": "CASSC",
            "cell_count": 1,
        },
    ]


def test_build_tcri_all_cell_public_viral_summary_uses_all_measured_cells() -> None:
    overlay = build_tcri_all_cell_public_viral_overlay(
        pd.DataFrame(
            {
                "dataset_id": ["yost", "yost", "yost"],
                "patient_id": ["P1", "P1", "P1"],
                "response": ["R", "R", "R"],
                "treatment": ["pre", "pre", "pre"],
                "cdr3_beta": ["CASSAAAA", "CASSBBBB", "CASSAAAT"],
                "cell_count": [4, 5, 1],
            }
        ),
        pd.DataFrame(
            [
                _viral_tcr("vdjdb:exact", "CASSAAAA"),
                _viral_tcr("vdjdb:near", "CASSAAAC"),
            ]
        ),
        max_cdr3b_edit_distance=1,
    )
    summary = build_tcri_all_cell_public_viral_summary(overlay)

    assert list(overlay.columns) == list(TCRI_ALL_CELL_PUBLIC_VIRAL_OVERLAY_COLUMNS)
    assert list(summary.columns) == list(TCRI_ALL_CELL_PUBLIC_VIRAL_SUMMARY_COLUMNS)

    row = summary.iloc[0]
    assert row["total_beta_chains"] == 3
    assert row["total_cells"] == 10
    assert row["public_viral_exact_beta_chains"] == 1
    assert row["public_viral_exact_cells"] == 4
    assert row["public_viral_exact_cell_fraction"] == 0.4
    assert row["public_viral_neighbor_beta_chains"] == 2
    assert row["public_viral_neighbor_cells"] == 5
    assert row["public_viral_neighbor_cell_fraction"] == 0.5
    assert round(row["overall_top_cell_fraction"], 3) == 0.5


def test_build_tcri_all_cell_rarefied_summary_counts_expected_richness() -> None:
    rarefied = build_tcri_all_cell_rarefied_summary(
        build_tcri_all_cell_public_viral_overlay(
            pd.DataFrame(
                {
                    "dataset_id": ["yost", "yost", "yost", "yost"],
                    "patient_id": ["P1", "P1", "P1", "P2"],
                    "response": ["R", "R", "R", "NR"],
                    "treatment": ["pre", "pre", "pre", "pre"],
                    "cdr3_beta": ["CASSAAAA", "CASSBBBB", "CASSAAAT", "CASSCCCC"],
                    "cell_count": [4, 5, 1, 4],
                }
            ),
            pd.DataFrame(
                [
                    _viral_tcr("vdjdb:exact", "CASSAAAA"),
                    _viral_tcr("vdjdb:near", "CASSAAAC"),
                ]
            ),
            max_cdr3b_edit_distance=1,
        ),
        rarefaction_depth=5,
    )

    assert list(rarefied.columns) == list(TCRI_ALL_CELL_RAREFIED_SUMMARY_COLUMNS)
    assert len(rarefied) == 1
    row = rarefied.iloc[0]
    assert row["total_cells"] == 10
    assert row["total_beta_chains"] == 3
    assert round(row["rarefied_beta_chains"], 3) == 2.472
    assert round(row["rarefied_public_viral_exact_beta_chains"], 3) == 0.976
    assert round(row["rarefied_public_viral_neighbor_beta_chains"], 3) == 1.476


def test_build_tcri_all_cell_rarefied_prepost_deltas_pairs_depth_ready_patients() -> None:
    deltas = build_tcri_all_cell_rarefied_prepost_deltas(
        pd.DataFrame(
            {
                "dataset_id": ["yost", "yost", "yost"],
                "patient_id": ["P1", "P1", "P2"],
                "response": ["R", "R", "NR"],
                "treatment": ["pre", "post", "pre"],
                "rarefaction_depth": [100, 100, 100],
                "total_cells": [110, 130, 120],
                "total_beta_chains": [20, 24, 30],
                "rarefied_beta_chains": [12.0, 15.0, 18.0],
                "rarefied_public_viral_exact_beta_chains": [1.0, 3.0, 5.0],
                "rarefied_public_viral_exact_beta_chain_fraction": [0.1, 0.2, 0.3],
                "rarefied_public_viral_neighbor_beta_chains": [2.0, 4.0, 6.0],
                "rarefied_public_viral_neighbor_beta_chain_fraction": [0.2, 0.4, 0.6],
            }
        )
    )

    assert list(deltas.columns) == list(TCRI_ALL_CELL_RAREFIED_PREPOST_DELTA_COLUMNS)
    assert len(deltas) == 1
    row = deltas.iloc[0]
    assert row["patient_id"] == "P1"
    assert row["delta_rarefied_beta_chains"] == 3.0
    assert row["delta_rarefied_public_viral_exact_beta_chains"] == 2.0
    assert round(row["delta_rarefied_public_viral_exact_beta_chain_fraction"], 3) == 0.1


def test_summarize_tcri_all_cell_rarefied_prepost_response_uses_medians() -> None:
    summary = summarize_tcri_all_cell_rarefied_prepost_response(
        pd.DataFrame(
            {
                "dataset_id": ["yost", "yost", "yost"],
                "patient_id": ["P1", "P2", "P3"],
                "response": ["R", "R", "NR"],
                "rarefaction_depth": [100, 100, 100],
                "pre_total_cells": [110, 200, 300],
                "post_total_cells": [120, 210, 330],
                "pre_rarefied_beta_chains": [10.0, 12.0, 20.0],
                "post_rarefied_beta_chains": [13.0, 17.0, 18.0],
                "delta_rarefied_beta_chains": [3.0, 5.0, -2.0],
                "pre_rarefied_public_viral_exact_beta_chains": [1.0, 2.0, 3.0],
                "post_rarefied_public_viral_exact_beta_chains": [2.0, 5.0, 4.0],
                "delta_rarefied_public_viral_exact_beta_chains": [1.0, 3.0, 1.0],
                "pre_rarefied_public_viral_exact_beta_chain_fraction": [
                    0.1,
                    0.2,
                    0.3,
                ],
                "post_rarefied_public_viral_exact_beta_chain_fraction": [
                    0.2,
                    0.4,
                    0.35,
                ],
                "delta_rarefied_public_viral_exact_beta_chain_fraction": [
                    0.1,
                    0.2,
                    0.05,
                ],
                "pre_rarefied_public_viral_neighbor_beta_chain_fraction": [
                    0.2,
                    0.4,
                    0.6,
                ],
                "post_rarefied_public_viral_neighbor_beta_chain_fraction": [
                    0.3,
                    0.8,
                    0.5,
                ],
                "delta_rarefied_public_viral_neighbor_beta_chain_fraction": [
                    0.1,
                    0.4,
                    -0.1,
                ],
            }
        )
    )

    assert list(summary.columns) == list(
        TCRI_ALL_CELL_RAREFIED_PREPOST_RESPONSE_COLUMNS
    )
    responders = summary.loc[summary["response"].eq("R")].iloc[0]
    assert responders["patient_count"] == 2
    assert responders["median_delta_rarefied_beta_chains"] == 4.0
    assert responders["median_delta_rarefied_public_viral_exact_beta_chains"] == 2.0
    assert round(
        responders["median_delta_rarefied_public_viral_neighbor_beta_chain_fraction"],
        3,
    ) == 0.25


def test_build_tcri_all_cell_prepost_deltas_pairs_patients() -> None:
    deltas = build_tcri_all_cell_prepost_deltas(
        pd.DataFrame(
            {
                "dataset_id": ["yost", "yost", "yost"],
                "patient_id": ["P1", "P1", "P2"],
                "response": ["R", "R", "NR"],
                "treatment": ["pre", "post", "pre"],
                "total_cells": [10, 30, 20],
                "total_beta_chains": [5, 9, 8],
                "public_viral_exact_cell_fraction": [0.1, 0.3, 0.2],
                "public_viral_exact_effective_beta_chains": [1.0, 3.0, 2.0],
                "overall_effective_beta_chains": [4.0, 7.0, 5.0],
                "overall_top_cell_fraction": [0.5, 0.2, 0.3],
            }
        )
    )

    assert list(deltas.columns) == list(TCRI_ALL_CELL_PREPOST_DELTA_COLUMNS)
    assert len(deltas) == 1
    row = deltas.iloc[0]
    assert row["patient_id"] == "P1"
    assert row["delta_total_cells"] == 20
    assert row["delta_total_beta_chains"] == 4
    assert round(row["delta_public_viral_exact_cell_fraction"], 3) == 0.2
    assert row["delta_public_viral_exact_effective_beta_chains"] == 2.0
    assert row["delta_overall_effective_beta_chains"] == 3.0
    assert row["delta_overall_top_cell_fraction"] == -0.3


def test_summarize_tcri_all_cell_prepost_response_uses_paired_medians() -> None:
    summary = summarize_tcri_all_cell_prepost_response(
        pd.DataFrame(
            {
                "dataset_id": ["yost", "yost", "yost"],
                "patient_id": ["P1", "P2", "P3"],
                "response": ["R", "R", "NR"],
                "pre_total_cells": [10, 100, 50],
                "post_total_cells": [20, 200, 60],
                "delta_total_cells": [10, 100, 10],
                "pre_total_beta_chains": [5, 30, 40],
                "post_total_beta_chains": [9, 50, 45],
                "delta_total_beta_chains": [4, 20, 5],
                "pre_public_viral_exact_cell_fraction": [0.1, 0.3, 0.4],
                "post_public_viral_exact_cell_fraction": [0.2, 0.5, 0.35],
                "delta_public_viral_exact_cell_fraction": [0.1, 0.2, -0.05],
                "pre_public_viral_exact_effective_beta_chains": [1, 2, 3],
                "post_public_viral_exact_effective_beta_chains": [2, 5, 4],
                "delta_public_viral_exact_effective_beta_chains": [1, 3, 1],
                "pre_overall_effective_beta_chains": [4, 10, 20],
                "post_overall_effective_beta_chains": [5, 20, 18],
                "delta_overall_effective_beta_chains": [1, 10, -2],
                "pre_overall_top_cell_fraction": [0.5, 0.4, 0.2],
                "post_overall_top_cell_fraction": [0.4, 0.1, 0.3],
                "delta_overall_top_cell_fraction": [-0.1, -0.3, 0.1],
            }
        )
    )

    assert list(summary.columns) == list(
        TCRI_ALL_CELL_PREPOST_RESPONSE_SUMMARY_COLUMNS
    )
    responders = summary.loc[summary["response"].eq("R")].iloc[0]
    assert responders["patient_count"] == 2
    assert responders["median_delta_total_cells"] == 55.0
    assert round(responders["median_delta_public_viral_exact_cell_fraction"], 3) == 0.15
    assert responders["median_delta_overall_top_cell_fraction"] == -0.2


def _tcri_cell_context_for_distances() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _tcri_context_row(1, "MD01-004", "NR", "MANA", "CASSAAAA", "cell-1"),
            _tcri_context_row(1, "MD01-004", "NR", "MANA", "CASSAAAA", "cell-2"),
            _tcri_context_row(
                2,
                "MD01-004",
                "NR",
                "Viral",
                "CASSAAAT",
                "cell-3",
                specificity="Viral (Influenza)",
            ),
            _tcri_context_row(
                2,
                "MD01-004",
                "NR",
                "Viral",
                "CASSAAAT",
                "cell-4",
                specificity="Viral (Influenza)",
            ),
            _tcri_context_row(
                3,
                "MD01-004",
                "NR",
                "Viral",
                "CASSGGGG",
                "cell-5",
                specificity="Viral (CMV, EBV, Influenza A)",
            ),
            _tcri_context_row(4, "MD01-005", "R", "MANA", "CASSCCCC", "cell-6"),
            _tcri_context_row(
                5,
                "MD01-006",
                "R",
                "Viral",
                "CASSGGGA",
                "cell-7",
                specificity="Viral (Influenza)",
            ),
            _tcri_context_row(
                6,
                "MD01-006",
                "R",
                "Viral",
                "CASSGGGT",
                "cell-8",
                specificity="Viral (Influenza)",
            ),
        ]
    )


def _tcri_context_row(
    figure4_row_id: int,
    patient_id: str,
    response: str,
    specificity_group: str,
    cdr3_beta: str,
    cell_id: str,
    specificity: str = "MANA",
) -> dict[str, object]:
    return {
        "figure4_row_id": figure4_row_id,
        "patient_id": patient_id,
        "response": response,
        "relapse": "N",
        "cdr3_beta": cdr3_beta,
        "figure4_specificity": specificity,
        "figure4_specificity_group": specificity_group,
        "cell_id": cell_id,
    }


def _viral_tcr(
    source_record: str,
    cdr3b: str,
    antigen_species: str = "CMV",
    epitope: str = "NLVPMVATV",
    hla: str = "HLA-A*02:01",
    vdjdb_score: int = 2,
) -> dict[str, object]:
    return {
        "source_record": source_record,
        "cdr3b": cdr3b,
        "epitope": epitope,
        "antigen_species": antigen_species,
        "hla": hla,
        "vdjdb_score": vdjdb_score,
    }


def _write_tarball(archive: Path, members: dict[str, bytes]) -> None:
    with tarfile.open(archive, "w:gz") as handle:
        for name, content in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(content)
            handle.addfile(info, fileobj=io.BytesIO(content))


def _tcri_cell(row_id: int, cell_id: str, cell_type: str) -> dict[str, object]:
    return {
        "patient_id": "MD01-005",
        "response": "R",
        "relapse": "N",
        "figure4_specificity_group": "MANA",
        "figure4_row_id": row_id,
        "cell_type": cell_type,
        "cell_id": cell_id,
    }
