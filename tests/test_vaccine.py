from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd

from tcrmimicry.vaccine import (
    HNSCC_TG4050_ANTIGEN_TCR_SUMMARY_COLUMNS,
    HNSCC_TG4050_EPITOPE_HLA_AUDIT_COLUMNS,
    HNSCC_TG4050_EXACT_VIRAL_REPORT_COLUMNS,
    HNSCC_TG4050_NATURE_TETRAMER_COLUMNS,
    HNSCC_TG4050_PAIRED_TCR_COLUMNS,
    build_hnscc_tg4050_epitope_hla_audit,
    build_hnscc_tg4050_exact_viral_report,
    build_hnscc_tg4050_nature_tetramer_map,
    build_hnscc_tg4050_paired_tcrs,
    build_hnscc_tg4050_viral_beta_neighbors,
    build_pdac_geo_patient_access,
    build_pdac_geo_sample_access,
    build_pdac_vaccine_paired_tcrs,
    build_pdac_vaccine_preexisting_clone_summary,
    build_pdac_vaccine_recall_viral_enrichment,
    build_pdac_vaccine_recall_viral_expansion_sensitivity,
    build_pdac_vaccine_tcr_sample_manifest,
    build_pdac_vaccine_viral_trajectory,
    build_rcc_vaccine_expanded_tcrs,
    build_rcc_vaccine_viral_beta_chain_summary,
    build_rcc_vaccine_viral_beta_matched_null,
    build_rcc_vaccine_viral_beta_neighbors,
    summarize_hnscc_tg4050_antigen_tcrs,
    summarize_hnscc_tg4050_viral_beta_neighbors,
    summarize_pdac_vaccine_paired_tcrs,
)


def test_build_pdac_geo_sample_access_parses_public_timepoints() -> None:
    samples = pd.DataFrame(
        [
            {
                "series_accession": "GSE222011",
                "sample_accession": "GSM1",
                "title": "CTMS1_presurgery_TCR",
                "modality": "scTCR",
            },
            {
                "series_accession": "GSE222011",
                "sample_accession": "GSM2",
                "title": "CTMS1_mFOL1-GEX",
                "modality": "unknown",
            },
        ]
    )
    files = pd.DataFrame(
        [
            {
                "record_type": "sample",
                "record_accession": "GSM1",
                "filename": "GSM1_CTMS1_presurgery_filtered_contig_annotations.csv.gz",
            },
            {
                "record_type": "series",
                "record_accession": "GSE222011",
                "filename": "GSE222011_RAW.tar",
            },
        ]
    )

    access = build_pdac_geo_sample_access(samples, files)

    assert access.loc[0, "patient_id"] == "CTMS1"
    assert access.loc[0, "timepoint"] == "mFOL1"
    assert access.loc[0, "assay"] == "GEX"
    assert access.loc[0, "phase"] == "post_vaccine"
    assert not access.loc[0, "has_public_file"]
    assert access.loc[1, "timepoint"] == "presurgery"
    assert access.loc[1, "assay"] == "TCR"
    assert access.loc[1, "phase"] == "pre_vaccine"
    assert access.loc[1, "has_public_file"]


def test_build_pdac_geo_patient_access_counts_pre_and_post_tcr() -> None:
    sample_access = pd.DataFrame(
        [
            {
                "patient_id": "CTMS1",
                "timepoint": "presurgery",
                "assay": "TCR",
                "phase": "pre_vaccine",
                "has_public_file": True,
            },
            {
                "patient_id": "CTMS1",
                "timepoint": "pcv1",
                "assay": "TCR",
                "phase": "post_vaccine",
                "has_public_file": True,
            },
            {
                "patient_id": "CTMS1",
                "timepoint": "pcv1",
                "assay": "GEX",
                "phase": "post_vaccine",
                "has_public_file": True,
            },
            {
                "patient_id": "CTMS10",
                "timepoint": "mFOL1",
                "assay": "TCR",
                "phase": "post_vaccine",
                "has_public_file": True,
            },
        ]
    )

    patient_access = build_pdac_geo_patient_access(sample_access)

    assert patient_access["patient_id"].tolist() == ["CTMS1", "CTMS10"]
    assert patient_access.loc[0, "public_tcr_sample_count"] == 2
    assert patient_access.loc[0, "public_gex_sample_count"] == 1
    assert patient_access.loc[0, "has_pre_vaccine_tcr"]
    assert patient_access.loc[0, "has_post_vaccine_tcr"]
    assert patient_access.loc[0, "public_tcr_timepoints"] == "presurgery;pcv1"
    assert patient_access.loc[1, "public_tcr_timepoints"] == "mFOL1"


def test_build_pdac_vaccine_tcr_sample_manifest_keeps_public_tcrs() -> None:
    manifest = build_pdac_vaccine_tcr_sample_manifest(
        pd.DataFrame(
            [
                {
                    "series_accession": "GSE222011",
                    "sample_accession": "GSM_TCR",
                    "patient_id": "CTMS1",
                    "timepoint": "presurgery",
                    "assay": "TCR",
                    "phase": "pre_vaccine",
                    "supplementary_filename": (
                        "GSM_TCR_CTMS1_presurgery_filtered_contig_annotations.csv.gz"
                    ),
                    "has_public_file": True,
                },
                {
                    "series_accession": "GSE222011",
                    "sample_accession": "GSM_GEX",
                    "patient_id": "CTMS1",
                    "timepoint": "presurgery",
                    "assay": "GEX",
                    "phase": "pre_vaccine",
                    "supplementary_filename": "GSM_GEX_CTMS1_presurgery.h5",
                    "has_public_file": True,
                },
            ]
        )
    )

    assert manifest["sample_accession"].tolist() == ["GSM_TCR"]
    assert manifest.loc[0, "contigs_file"].endswith(
        "filtered_contig_annotations.csv.gz"
    )


def test_build_pdac_vaccine_paired_tcrs_reads_contig_files(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    pd.DataFrame(
        [
            _contig("BC1", "TRA", "TRAV1", "TRAJ1", "CAASGGSQGNLIF", 4, "clonotype1"),
            _contig("BC1", "TRB", "TRBV1", "TRBJ1", "CASSLGQETQYF", 7, "clonotype1"),
            _contig("BC2", "TRB", "TRBV2", "TRBJ2", "CASSDROP", 5, "clonotype2"),
        ]
    ).to_csv(
        raw_dir / "GSM1_filtered_contig_annotations.csv.gz",
        index=False,
    )
    manifest = pd.DataFrame(
        [
            {
                "series_accession": "GSE222011",
                "sample_accession": "GSM1",
                "patient_id": "CTMS1",
                "timepoint": "pcv1",
                "phase": "post_vaccine",
                "contigs_file": "GSM1_filtered_contig_annotations.csv.gz",
            }
        ]
    )

    paired = build_pdac_vaccine_paired_tcrs(raw_dir, manifest)
    summary = summarize_pdac_vaccine_paired_tcrs(manifest, paired)

    assert len(paired) == 1
    assert paired.loc[0, "cell_id"] == "GSM1:BC1"
    assert paired.loc[0, "patient_id"] == "CTMS1"
    assert paired.loc[0, "timepoint"] == "pcv1"
    assert paired.loc[0, "phase"] == "post_vaccine"
    assert paired.loc[0, "cdr3a"] == "CAASGGSQGNLIF"
    assert paired.loc[0, "cdr3b"] == "CASSLGQETQYF"
    assert paired.loc[0, "tra_umis"] == 4
    assert paired.loc[0, "trb_umis"] == 7
    assert paired.loc[0, "clonotype_frequency"] == 1
    assert summary.loc[0, "paired_cell_count"] == 1
    assert summary.loc[0, "paired_clonotype_count"] == 1


def test_build_pdac_vaccine_preexisting_clone_summary_counts_exact_recall() -> None:
    summary = build_pdac_vaccine_preexisting_clone_summary(
        pd.DataFrame(
            [
                _pdac_paired_tcr("pre:1", "CTMS1", "pre_vaccine", "pre", "A", "B"),
                _pdac_paired_tcr("post:1", "CTMS1", "post_vaccine", "pcv1", "A", "B"),
                _pdac_paired_tcr("post:2", "CTMS1", "post_vaccine", "pcv1", "C", "D"),
                _pdac_paired_tcr("other:1", "CTMS2", "post_vaccine", "pcv1", "A", "B"),
            ]
        )
    )

    ctms1 = summary.set_index("patient_id").loc["CTMS1"]
    ctms2 = summary.set_index("patient_id").loc["CTMS2"]
    assert ctms1["post_paired_cell_count"] == 2
    assert ctms1["post_alpha_beta_count"] == 2
    assert ctms1["pre_vaccine_alpha_beta_count"] == 1
    assert ctms1["recalled_cell_count"] == 1
    assert ctms1["recalled_alpha_beta_count"] == 1
    assert ctms1["recalled_alpha_beta_fraction"] == 0.5
    assert ctms2["pre_vaccine_alpha_beta_count"] == 0
    assert ctms2["recalled_alpha_beta_count"] == 0


def test_build_pdac_vaccine_viral_trajectory_scores_recalled_alpha_betas() -> None:
    trajectory = build_pdac_vaccine_viral_trajectory(
        paired_tcrs=pd.DataFrame(
            [
                _pdac_paired_tcr(
                    "pre:1",
                    "CTMS1",
                    "pre_vaccine",
                    "presurgery",
                    "CAASAAAQGNLIF",
                    "CASSAAAQYF",
                ),
                _pdac_paired_tcr(
                    "post:1",
                    "CTMS1",
                    "post_vaccine",
                    "pcv1",
                    "CAASAAAQGNLIF",
                    "CASSAAAQYF",
                ),
                _pdac_paired_tcr(
                    "post:2",
                    "CTMS1",
                    "post_vaccine",
                    "pcv1",
                    "CAASAATQGNLIF",
                    "CASSAATQYF",
                ),
                _pdac_paired_tcr(
                    "post:3",
                    "CTMS1",
                    "post_vaccine",
                    "pcv1",
                    "CAASGGGQGNLIF",
                    "CASSGGGYEQYF",
                ),
            ]
        ),
        viral_tcrs=pd.DataFrame([_viral_beta("vdjdb:exact", cdr3b="CASSAAAQYF")]),
    )

    counts = trajectory.set_index(["preexisting_status", "viral_beta_status"])["alpha_beta_count"]
    assert counts.loc[("preexisting", "exact")] == 1
    assert counts.loc[("not_seen_pre", "one_edit")] == 1
    assert counts.loc[("not_seen_pre", "none")] == 1


def test_build_pdac_vaccine_recall_viral_enrichment_counts_unique_post_clones() -> None:
    paired = pd.DataFrame(
        [
            _pdac_paired_tcr(
                "pre:1",
                "CTMS1",
                "pre_vaccine",
                "presurgery",
                "CAASAAAQGNLIF",
                "CASSAAAQYF",
            ),
            _pdac_paired_tcr(
                "pre:2",
                "CTMS1",
                "pre_vaccine",
                "presurgery",
                "CAASGGGQGNLIF",
                "CASSGGGYEQYF",
            ),
            _pdac_paired_tcr(
                "pcv1:1",
                "CTMS1",
                "post_vaccine",
                "pcv1",
                "CAASAAAQGNLIF",
                "CASSAAAQYF",
            ),
            _pdac_paired_tcr(
                "pcv5:1",
                "CTMS1",
                "post_vaccine",
                "pcv5",
                "CAASAAAQGNLIF",
                "CASSAAAQYF",
            ),
            _pdac_paired_tcr(
                "pcv1:2",
                "CTMS1",
                "post_vaccine",
                "pcv1",
                "CAASAATQGNLIF",
                "CASSAATQYF",
            ),
            _pdac_paired_tcr(
                "pcv1:3",
                "CTMS1",
                "post_vaccine",
                "pcv1",
                "CAASGGGQGNLIF",
                "CASSGGGYEQYF",
            ),
            _pdac_paired_tcr(
                "pcv1:4",
                "CTMS1",
                "post_vaccine",
                "pcv1",
                "CAASTTTQGNLIF",
                "CASSGGGNEQYF",
            ),
            _pdac_paired_tcr(
                "pcv1:5",
                "CTMS10",
                "post_vaccine",
                "pcv1",
                "CAASAAAQGNLIF",
                "CASSAAAQYF",
            ),
        ]
    )
    viral = pd.DataFrame([_viral_beta("vdjdb:exact", cdr3b="CASSAAAQYF")])

    enrichment = build_pdac_vaccine_recall_viral_enrichment(
        paired_tcrs=paired,
        viral_tcrs=pd.DataFrame([_viral_beta("vdjdb:exact", cdr3b="CASSAAAQYF")]),
    )
    sensitivity = build_pdac_vaccine_recall_viral_expansion_sensitivity(
        paired_tcrs=paired,
        viral_tcrs=viral,
        min_post_paired_cell_counts=(1, 2),
    )

    assert enrichment["patient_id"].tolist() == ["CTMS1"]
    row = enrichment.iloc[0]
    assert row["pre_vaccine_alpha_beta_count"] == 2
    assert row["post_alpha_beta_count"] == 4
    assert row["preexisting_alpha_beta_count"] == 2
    assert row["not_seen_pre_alpha_beta_count"] == 2
    assert row["preexisting_viral_beta_count"] == 1
    assert row["not_seen_pre_viral_beta_count"] == 1
    assert row["preexisting_exact_count"] == 1
    assert row["not_seen_pre_one_edit_count"] == 1
    assert row["log2_pseudocount_odds_ratio"] == 0.0
    assert sensitivity["min_post_paired_cell_count"].tolist() == [1, 2]
    assert sensitivity["post_alpha_beta_count"].tolist() == [4, 1]


def test_build_hnscc_tg4050_paired_tcrs_joins_top_tetramer_tags(
    tmp_path: Path,
) -> None:
    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    pd.DataFrame(
        [
            _contig("cell1", "TRA", "TRAV1", "TRAJ1", "CAA", 2, "clonotype1"),
            _contig("cell1", "TRB", "TRBV1", "TRBJ1", "CBB", 3, "clonotype1"),
            _contig("cell2", "TRA", "TRAV2", "TRAJ2", "CCC", 4, "clonotype2"),
            _contig("cell2", "TRB", "TRBV2", "TRBJ2", "CDD", 5, "clonotype2"),
            _contig("untagged", "TRA", "TRAV3", "TRAJ3", "CEE", 6, "clonotype3"),
            _contig("untagged", "TRB", "TRBV3", "TRBJ3", "CFF", 7, "clonotype3"),
        ]
    ).to_csv(
        raw_dir / "GSM9651079_SCTCR_filtered_contig_annotations.csv.gz",
        index=False,
        compression="gzip",
    )
    pd.DataFrame(
        [
            ["ENSG1", "GENE1", "Gene Expression"],
            ["02-YV-9", "02-YV-9", "Antibody Capture"],
            ["02-MVA", "02-MVA", "Antibody Capture"],
        ]
    ).to_csv(
        raw_dir / "GSM9651077_TG4050_features.tsv.gz",
        sep="\t",
        index=False,
        header=False,
        compression="gzip",
    )
    pd.Series(["cell1", "cell2", "untagged"]).to_csv(
        raw_dir / "GSM9651077_TG4050_barcodes.tsv.gz",
        sep="\t",
        index=False,
        header=False,
        compression="gzip",
    )
    with gzip.open(raw_dir / "GSM9651077_TG4050_matrix.mtx.gz", "wt") as handle:
        handle.write(
            "%%MatrixMarket matrix coordinate integer general\n"
            "%metadata_json: {}\n"
            "3 3 4\n"
            "2 1 9\n"
            "3 1 1\n"
            "2 2 2\n"
            "3 2 6"
        )

    paired = build_hnscc_tg4050_paired_tcrs(raw_dir)
    summary = summarize_hnscc_tg4050_antigen_tcrs(paired)

    assert list(paired.columns) == list(HNSCC_TG4050_PAIRED_TCR_COLUMNS)
    assert paired["barcode"].tolist() == ["cell2", "cell1"]
    assert paired["top_feature_name"].tolist() == ["02-MVA", "02-YV-9"]
    assert paired["top_feature_count"].tolist() == [6, 9]
    assert paired["patient_id"].tolist() == ["TG4050-02", "TG4050-02"]
    assert paired["antigen_code"].tolist() == ["MVA", "YV-9"]
    assert paired["feature_class"].tolist() == [
        "viral_control",
        "vaccine_neoantigen",
    ]
    assert list(summary.columns) == list(HNSCC_TG4050_ANTIGEN_TCR_SUMMARY_COLUMNS)
    assert summary["paired_cell_count"].tolist() == [1, 1]


def test_build_hnscc_tg4050_viral_beta_neighbors_summarizes_by_top_tag() -> None:
    paired_tcrs = pd.DataFrame(
        [
            _hnscc_tg4050_paired_tcr(
                "cell1",
                "01-CL-9",
                "CL-9",
                "vaccine_neoantigen",
                "CASSAAAQYF",
            ),
            _hnscc_tg4050_paired_tcr(
                "cell2",
                "01-CL-9",
                "CL-9",
                "vaccine_neoantigen",
                "CASSAAAQYF",
            ),
            _hnscc_tg4050_paired_tcr(
                "cell3",
                "01-CL-9",
                "CL-9",
                "vaccine_neoantigen",
                "CASSAATQYF",
            ),
            _hnscc_tg4050_paired_tcr(
                "cell4",
                "02-CMV",
                "CMV",
                "viral_control",
                "CASSNOHIT",
            ),
        ]
    )
    viral_tcrs = pd.DataFrame(
        [
            _viral_beta("vdjdb:exact", cdr3b="CASSAAAQYF"),
            _viral_beta("vdjdb:near", cdr3b="CASSAATQFF"),
        ]
    )

    neighbors = build_hnscc_tg4050_viral_beta_neighbors(
        paired_tcrs=paired_tcrs,
        viral_tcrs=viral_tcrs,
        max_cdr3b_edit_distance=1,
    )
    summary = summarize_hnscc_tg4050_viral_beta_neighbors(
        paired_tcrs=paired_tcrs,
        viral_neighbors=neighbors,
    )

    assert neighbors["cdr3b_edit_distance"].tolist() == [0, 1, 1]
    cl9, cmv = summary.to_dict("records")
    assert cl9["top_feature_name"] == "01-CL-9"
    assert cl9["feature_class"] == "vaccine_neoantigen"
    assert cl9["alpha_beta_count"] == 2
    assert cl9["paired_cell_count"] == 3
    assert cl9["exact_cdr3b_alpha_beta_count"] == 1
    assert cl9["one_edit_alpha_beta_count"] == 1
    assert cl9["viral_neighbor_cell_count"] == 3
    assert cl9["exact_cdr3b_cell_count"] == 2
    assert cl9["one_edit_cell_count"] == 1
    assert cl9["viral_neighbor_alpha_beta_fraction"] == 1.0
    assert cl9["exact_cdr3b_cell_fraction"] == 2 / 3
    assert cmv["top_feature_name"] == "02-CMV"
    assert cmv["viral_neighbor_alpha_beta_count"] == 0
    assert cmv["viral_species"] == ""


def test_build_hnscc_tg4050_exact_viral_report_ranks_exact_vaccine_tags() -> None:
    report = build_hnscc_tg4050_exact_viral_report(
        pd.DataFrame(
            [
                {
                    "patient_id": "TG4050-02",
                    "top_feature_name": "02-YV-9",
                    "antigen_code": "YV-9",
                    "feature_class": "vaccine_neoantigen",
                    "alpha_beta_count": 10,
                    "paired_cell_count": 40,
                    "exact_cdr3b_alpha_beta_count": 2,
                    "exact_cdr3b_cell_count": 8,
                    "viral_species_count": 1,
                    "viral_species": "YFV",
                },
                {
                    "patient_id": "TG4050-01",
                    "top_feature_name": "01-CL-9",
                    "antigen_code": "CL-9",
                    "feature_class": "vaccine_neoantigen",
                    "alpha_beta_count": 10,
                    "paired_cell_count": 40,
                    "exact_cdr3b_alpha_beta_count": 0,
                    "exact_cdr3b_cell_count": 0,
                    "viral_species_count": 0,
                    "viral_species": "",
                },
                {
                    "patient_id": "TG4050-02",
                    "top_feature_name": "02-CMV",
                    "antigen_code": "CMV",
                    "feature_class": "viral_control",
                    "alpha_beta_count": 10,
                    "paired_cell_count": 40,
                    "exact_cdr3b_alpha_beta_count": 7,
                    "exact_cdr3b_cell_count": 30,
                    "viral_species_count": 1,
                    "viral_species": "CMV",
                },
            ]
        )
    )

    assert list(report.columns) == list(HNSCC_TG4050_EXACT_VIRAL_REPORT_COLUMNS)
    assert report["top_feature_name"].tolist() == ["02-YV-9", "01-CL-9", "02-CMV"]
    assert report["rank"].tolist() == [1, 2, 3]
    assert report["exact_cdr3b_alpha_beta_fraction"].tolist() == [0.2, 0.0, 0.7]
    assert report["exact_cdr3b_cell_fraction"].tolist() == [0.2, 0.0, 0.75]
    assert report["interpretation"].tolist() == [
        "vaccine tag with multiple exact public viral beta-chain reuse events",
        "no exact public viral beta-chain reuse",
        "viral-control tag with expected exact public viral beta-chain reuse",
    ]


def test_build_hnscc_tg4050_nature_tetramer_map_summarizes_public_labels() -> None:
    nature_map = build_hnscc_tg4050_nature_tetramer_map(
        fig4g=pd.DataFrame(
            [
                {
                    "Neoantigen": "HN13_NeoCP_B1801",
                    "clonotype": "clonotype19",
                    "n_cells": 87,
                },
                {
                    "Neoantigen": "HN13_NeoCP_B1801",
                    "clonotype": "clonotype17",
                    "n_cells": 67,
                },
                {
                    "Neoantigen": "HN02_FLU_A0201",
                    "clonotype": "clonotype1",
                    "n_cells": 4,
                },
            ]
        ),
        clonotypes=pd.DataFrame(
            [
                {"Tetramer": "Pt HN13 NeoCP-Tet", "n_cells": 11},
                {"Tetramer": "Pt HN13 NeoCP-Tet", "n_cells": 13},
                {"Tetramer": "Pt HN02 Flu-Tet", "n_cells": 3},
            ]
        ),
    )

    assert list(nature_map.columns) == list(HNSCC_TG4050_NATURE_TETRAMER_COLUMNS)
    neo = nature_map.set_index(["nature_patient_id", "nature_tetramer"]).loc[
        ("HN13", "NeoCP")
    ]
    flu = nature_map.set_index(["nature_patient_id", "nature_tetramer"]).loc[
        ("HN02", "FLU")
    ]
    assert neo["feature_class"] == "vaccine_neoantigen"
    assert neo["hla"] == "HLA-B*18:01"
    assert neo["fig4g_cell_count"] == 154
    assert neo["fig4g_clonotype_count"] == 2
    assert neo["supplement_cell_count"] == 24
    assert neo["supplement_clonotype_count"] == 2
    assert not neo["exact_peptide_public"]
    assert flu["feature_class"] == "viral_control"
    assert flu["hla"] == "HLA-A*02:01"


def test_build_hnscc_tg4050_epitope_hla_audit_marks_missing_exact_inputs() -> None:
    audit = build_hnscc_tg4050_epitope_hla_audit(
        antigen_summary=pd.DataFrame(
            [
                {
                    "patient_id": "TG4050-02",
                    "top_feature_name": "02-YV-9",
                    "antigen_code": "YV-9",
                    "feature_class": "vaccine_neoantigen",
                    "paired_cell_count": 8,
                    "paired_alpha_beta_count": 7,
                },
                {
                    "patient_id": "TG4050-21",
                    "top_feature_name": "21-WV-9",
                    "antigen_code": "WV-9",
                    "feature_class": "vaccine_neoantigen",
                    "paired_cell_count": 4,
                    "paired_alpha_beta_count": 3,
                },
                {
                    "patient_id": "TG4050-02",
                    "top_feature_name": "02-CMV",
                    "antigen_code": "CMV",
                    "feature_class": "viral_control",
                    "paired_cell_count": 20,
                    "paired_alpha_beta_count": 12,
                },
            ]
        ),
        feature_reference=pd.DataFrame(
            {"feature_reference_name": ["02YV9", "02CMV", "21WW9"]}
        ),
    )

    assert list(audit.columns) == list(HNSCC_TG4050_EPITOPE_HLA_AUDIT_COLUMNS)
    yv = audit.set_index("top_feature_name").loc["02-YV-9"]
    wv = audit.set_index("top_feature_name").loc["21-WV-9"]
    cmv = audit.set_index("top_feature_name").loc["02-CMV"]
    assert yv["peptide_length"] == 9
    assert yv["geo_citeseq_feature_public"]
    assert yv["geo_series_barcode_public"]
    assert not yv["exact_peptide_public"]
    assert not yv["exact_hla_public"]
    assert not yv["model_ready"]
    assert yv["mapping_status"] == "missing_exact_peptide_hla"
    assert not wv["geo_series_barcode_public"]
    assert cmv["peptide_length"] == 0
    assert cmv["mapping_status"] == "viral_control_context_only"


def test_build_rcc_vaccine_expanded_tcrs_splits_beta_clonotypes() -> None:
    expanded = build_rcc_vaccine_expanded_tcrs(
        pd.DataFrame(
            [
                {
                    "ClonotypeID": "TRBV27,TRBJ2-5,CASSSAGARETQYF",
                    "Patient ID": "RCC101",
                    "Phenotype": "Unresolved",
                },
                {
                    "ClonotypeID": "TRBV28,TRBJ2-7,casiPIGTGKTYEQYF",
                    "Patient ID": "RCC102",
                    "Phenotype": "CD8",
                },
            ]
        )
    )

    assert expanded["study_id"].unique().tolist() == ["rcc_pcv_braun_2025"]
    assert expanded.loc[0, "patient_id"] == "RCC101"
    assert expanded.loc[0, "trbv"] == "TRBV27"
    assert expanded.loc[0, "trbj"] == "TRBJ2-5"
    assert expanded.loc[0, "cdr3b"] == "CASSSAGARETQYF"
    assert expanded.loc[0, "phenotype"] == "Unresolved"
    assert expanded.loc[1, "cdr3b"] == "CASIPIGTGKTYEQYF"


def test_build_rcc_vaccine_viral_beta_neighbors_keeps_nearest_public_betas() -> None:
    expanded_tcrs = pd.DataFrame(
        [
            {
                "study_id": "rcc_pcv_braun_2025",
                "patient_id": "RCC101",
                "trbv": "TRBV27",
                "trbj": "TRBJ2-5",
                "cdr3b": "CASSSAGARETQYF",
                "phenotype": "CD8",
            }
        ]
    )
    viral_tcrs = pd.DataFrame(
        [
            _viral_beta(
                "vdjdb:exact-other-genes",
                cdr3b="CASSSAGARETQYF",
                trbv="TRBV28",
                trbj="TRBJ1-1",
                vdjdb_score=3,
            ),
            _viral_beta("vdjdb:exact", cdr3b="CASSSAGARETQYF"),
            _viral_beta("vdjdb:near", cdr3b="CASSSAGARETQFF", vdjdb_score=2),
            _viral_beta("vdjdb:far", cdr3b="CASSNEGATIVE"),
        ]
    )

    neighbors = build_rcc_vaccine_viral_beta_neighbors(
        expanded_tcrs,
        viral_tcrs,
        max_cdr3b_edit_distance=1,
    )

    assert neighbors["viral_source_record"].tolist() == [
        "vdjdb:exact",
        "vdjdb:exact-other-genes",
        "vdjdb:near",
    ]
    assert neighbors["cdr3b_edit_distance"].tolist() == [0, 0, 1]
    assert neighbors["cdr3b_match"].tolist() == [True, True, False]
    assert neighbors["trbv_match"].tolist() == [True, False, True]
    assert neighbors["trbj_match"].tolist() == [True, False, True]
    assert neighbors["viral_antigen_species"].tolist() == ["YFV", "YFV", "YFV"]


def test_build_rcc_vaccine_viral_beta_neighbors_returns_empty_schema_without_hits() -> None:
    neighbors = build_rcc_vaccine_viral_beta_neighbors(
        pd.DataFrame(
            [
                {
                    "study_id": "rcc_pcv_braun_2025",
                    "patient_id": "RCC101",
                    "trbv": "TRBV27",
                    "trbj": "TRBJ2-5",
                    "cdr3b": "CASSSAGARETQYF",
                    "phenotype": "CD8",
                }
            ]
        ),
        pd.DataFrame([_viral_beta("vdjdb:far", cdr3b="CASSNEGATIVE")]),
        max_cdr3b_edit_distance=1,
    )

    assert neighbors.empty


def test_build_rcc_vaccine_viral_beta_chain_summary_keeps_no_hit_chains() -> None:
    expanded_tcrs = pd.DataFrame(
        [
            {
                "study_id": "rcc_pcv_braun_2025",
                "patient_id": "RCC101",
                "trbv": "TRBV27",
                "trbj": "TRBJ2-5",
                "cdr3b": "CASSSAGARETQYF",
                "phenotype": "CD8",
            },
            {
                "study_id": "rcc_pcv_braun_2025",
                "patient_id": "RCC101",
                "trbv": "TRBV7-9",
                "trbj": "TRBJ1-1",
                "cdr3b": "CASSNOHIT",
                "phenotype": "CD4",
            },
        ]
    )
    neighbors = build_rcc_vaccine_viral_beta_neighbors(
        expanded_tcrs.head(1),
        pd.DataFrame(
            [
                _viral_beta("vdjdb:exact", cdr3b="CASSSAGARETQYF"),
                _viral_beta("vdjdb:near", cdr3b="CASSSAGARETQFF"),
            ]
        ),
        max_cdr3b_edit_distance=1,
    )

    summary = build_rcc_vaccine_viral_beta_chain_summary(expanded_tcrs, neighbors)

    exact = summary.set_index("cdr3b").loc["CASSSAGARETQYF"]
    no_hit = summary.set_index("cdr3b").loc["CASSNOHIT"]
    assert exact["viral_beta_status"] == "exact"
    assert exact["viral_neighbor_count"] == 2
    assert exact["exact_cdr3b_neighbor_count"] == 1
    assert exact["one_edit_neighbor_count"] == 1
    assert exact["min_cdr3b_edit_distance"] == 0
    assert exact["viral_species"] == "YFV"
    assert no_hit["viral_beta_status"] == "none"
    assert no_hit["viral_neighbor_count"] == 0
    assert no_hit["viral_species"] == ""


def test_build_rcc_vaccine_viral_beta_matched_null_samples_real_background() -> None:
    expanded_tcrs = pd.DataFrame(
        [
            {
                "study_id": "rcc_pcv_braun_2025",
                "patient_id": "RCC101",
                "trbv": "TRBV27",
                "trbj": "TRBJ1-1",
                "cdr3b": "CASSAAAQYF",
                "phenotype": "CD8",
            },
            {
                "study_id": "rcc_pcv_braun_2025",
                "patient_id": "RCC101",
                "trbv": "TRBV7-9",
                "trbj": "TRBJ2-1",
                "cdr3b": "CASSGGGNEQFF",
                "phenotype": "CD4",
            },
        ]
    )
    background_tcrs = pd.DataFrame(
        [
            {
                "trbv": "TRBV27",
                "trbj": "TRBJ1-1",
                "cdr3b": "CASSAATQYF",
            },
            {
                "trbv": "TRBV7-9",
                "trbj": "TRBJ1-2",
                "cdr3b": "CASSLLLLNEQF",
            },
        ]
    )
    viral_tcrs = pd.DataFrame([_viral_beta("vdjdb:exact", cdr3b="CASSAAAQYF")])

    null = build_rcc_vaccine_viral_beta_matched_null(
        expanded_tcrs,
        background_tcrs,
        viral_tcrs,
        permutation_count=3,
        random_state=1,
    )

    assert null["comparison"].tolist() == [
        "observed",
        "matched_null",
        "matched_null",
        "matched_null",
    ]
    assert null["exact_total"].tolist() == [1, 0, 0, 0]
    assert null["one_edit_total"].tolist() == [0, 1, 1, 1]
    assert null["viral_neighbor_total"].tolist() == [1, 1, 1, 1]
    assert null["same_trbj_length_sampled_total"].tolist() == [0, 1, 1, 1]
    assert null["same_length_sampled_total"].tolist() == [0, 1, 1, 1]
    assert null["global_sampled_total"].tolist() == [0, 0, 0, 0]


def _viral_beta(
    source_record: str,
    cdr3b: str,
    vdjdb_score: int = 0,
    trbv: str = "TRBV27",
    trbj: str = "TRBJ2-5",
) -> dict[str, object]:
    return {
        "source_db": "VDJdb",
        "source_record": source_record,
        "complex_id": source_record,
        "cdr3a": "",
        "trav": "",
        "traj": "",
        "cdr3b": cdr3b,
        "trbv": trbv,
        "trbj": trbj,
        "epitope": "LLWNGPMAV",
        "epitope_source": "NS4B",
        "antigen_species": "YFV",
        "hla": "HLA-A*02:01",
        "mhc_a": "HLA-A*02:01",
        "mhc_b": "B2M",
        "mhc_class": "MHCI",
        "vdjdb_score": vdjdb_score,
        "reference": "PMID:1",
    }


def _contig(
    barcode: str,
    chain: str,
    v_gene: str,
    j_gene: str,
    cdr3: str,
    umis: int,
    raw_clonotype_id: str,
) -> dict[str, object]:
    return {
        "barcode": barcode,
        "is_cell": True,
        "contig_id": f"{barcode}_{chain}",
        "high_confidence": True,
        "length": 400,
        "chain": chain,
        "v_gene": v_gene,
        "j_gene": j_gene,
        "full_length": True,
        "productive": True,
        "cdr3": cdr3,
        "reads": umis * 10,
        "umis": umis,
        "raw_clonotype_id": raw_clonotype_id,
    }


def _hnscc_tg4050_paired_tcr(
    cell_id: str,
    top_feature_name: str,
    antigen_code: str,
    feature_class: str,
    cdr3b: str,
) -> dict[str, object]:
    return {
        "cell_id": f"GSM9651079:{cell_id}",
        "sample_accession": "GSM9651079",
        "gex_sample_accession": "GSM9651077",
        "barcode": cell_id,
        "top_feature_name": top_feature_name,
        "top_feature_count": 10,
        "top_feature_fraction": 0.9,
        "patient_id": "TG4050-01" if top_feature_name.startswith("01-") else "TG4050-02",
        "antigen_code": antigen_code,
        "feature_class": feature_class,
        "sample_clonotype_id": f"GSM9651079:{cell_id}",
        "raw_clonotype_id": cell_id,
        "clonotype_frequency": 1,
        "clonotype_proportion": 0.1,
        "trav": "TRAV1",
        "traj": "TRAJ1",
        "cdr3a": "CAATEST",
        "trbv": "TRBV27",
        "trbj": "TRBJ2-5",
        "cdr3b": cdr3b,
        "tra_umis": 3,
        "trb_umis": 4,
        "tra_reads": 30,
        "trb_reads": 40,
    }


def _pdac_paired_tcr(
    cell_id: str,
    patient_id: str,
    phase: str,
    timepoint: str,
    cdr3a: str,
    cdr3b: str,
) -> dict[str, object]:
    return {
        "cell_id": cell_id,
        "sample_accession": cell_id.split(":", maxsplit=1)[0],
        "patient_id": patient_id,
        "timepoint": timepoint,
        "phase": phase,
        "barcode": cell_id,
        "trav": "TRAV1",
        "traj": "TRAJ1",
        "cdr3a": cdr3a,
        "trbv": "TRBV1",
        "trbj": "TRBJ1",
        "cdr3b": cdr3b,
    }
