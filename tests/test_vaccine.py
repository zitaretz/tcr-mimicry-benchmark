from __future__ import annotations

import pandas as pd

from tcrmimicry.vaccine import (
    build_pdac_geo_patient_access,
    build_pdac_geo_sample_access,
    build_rcc_vaccine_expanded_tcrs,
    build_rcc_vaccine_viral_beta_chain_summary,
    build_rcc_vaccine_viral_beta_matched_null,
    build_rcc_vaccine_viral_beta_neighbors,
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
