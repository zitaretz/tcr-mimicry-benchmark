from __future__ import annotations

import pandas as pd

from tcrmimicry.vaccine import (
    build_pdac_geo_patient_access,
    build_pdac_geo_sample_access,
    build_rcc_vaccine_expanded_tcrs,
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
