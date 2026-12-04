"""Cancer-vaccine public-access summaries."""

from __future__ import annotations

import re

import pandas as pd

PDAC_SAMPLE_ACCESS_COLUMNS = (
    "series_accession",
    "sample_accession",
    "patient_id",
    "timepoint",
    "assay",
    "phase",
    "title",
    "modality",
    "supplementary_filename",
    "has_public_file",
)

PDAC_PATIENT_ACCESS_COLUMNS = (
    "patient_id",
    "public_tcr_sample_count",
    "public_gex_sample_count",
    "has_pre_vaccine_tcr",
    "has_post_vaccine_tcr",
    "public_tcr_timepoints",
)

RCC_VACCINE_TCR_COLUMNS = (
    "study_id",
    "patient_id",
    "trbv",
    "trbj",
    "cdr3b",
    "phenotype",
)

_PDAC_TITLE = re.compile(r"^CTMS(?P<patient>\d+)_(?P<timepoint>.+?)[-_](?P<assay>TCR|GEX)$")
_PDAC_TIMEPOINT_PREFIX_ORDER = {
    "presurgery": 0,
    "atezo": 1,
    "pcv": 2,
    "mFOL": 3,
    "followup": 4,
}


def build_pdac_geo_sample_access(
    samples: pd.DataFrame,
    supplementary_files: pd.DataFrame,
) -> pd.DataFrame:
    """Annotate public GSE222011 single-cell samples by patient/timepoint."""
    if samples.empty:
        return pd.DataFrame(columns=PDAC_SAMPLE_ACCESS_COLUMNS)

    sample_files = (
        supplementary_files.loc[
            supplementary_files.get("record_type", pd.Series(dtype=str)).eq("sample"),
            ["record_accession", "filename"],
        ]
        .dropna()
        .rename(
            columns={
                "record_accession": "sample_accession",
                "filename": "supplementary_filename",
            }
        )
        .drop_duplicates("sample_accession")
    )

    access = samples.merge(sample_files, on="sample_accession", how="left")
    parsed = access["title"].fillna("").astype(str).str.extract(_PDAC_TITLE)
    access["patient_id"] = "CTMS" + parsed["patient"].fillna("")
    access["timepoint"] = parsed["timepoint"].fillna("")
    access["assay"] = parsed["assay"].fillna("")
    access["phase"] = access["timepoint"].map(_pdac_timepoint_phase)
    access["has_public_file"] = access["supplementary_filename"].fillna("").ne("")

    return (
        access.loc[:, PDAC_SAMPLE_ACCESS_COLUMNS]
        .sort_values(
            ["patient_id", "timepoint", "assay"],
            kind="stable",
        )
        .reset_index(drop=True)
    )


def build_pdac_geo_patient_access(sample_access: pd.DataFrame) -> pd.DataFrame:
    """Summarize public PDAC vaccine scTCR/GEX files by patient."""
    if sample_access.empty:
        return pd.DataFrame(columns=PDAC_PATIENT_ACCESS_COLUMNS)

    rows = []
    for patient_id, patient_samples in sample_access.groupby("patient_id", sort=True):
        tcr = patient_samples.loc[
            patient_samples["assay"].eq("TCR") & patient_samples["has_public_file"]
        ]
        gex = patient_samples.loc[
            patient_samples["assay"].eq("GEX") & patient_samples["has_public_file"]
        ]
        tcr_timepoints = tcr["timepoint"].drop_duplicates().sort_values(
            key=lambda timepoints: timepoints.map(_pdac_timepoint_sort_key),
        )
        rows.append(
            {
                "patient_id": patient_id,
                "public_tcr_sample_count": len(tcr),
                "public_gex_sample_count": len(gex),
                "has_pre_vaccine_tcr": tcr["phase"].eq("pre_vaccine").any(),
                "has_post_vaccine_tcr": tcr["phase"].eq("post_vaccine").any(),
                "public_tcr_timepoints": ";".join(tcr_timepoints),
            }
        )

    return pd.DataFrame(rows, columns=PDAC_PATIENT_ACCESS_COLUMNS)


def build_rcc_vaccine_expanded_tcrs(clonotypes: pd.DataFrame) -> pd.DataFrame:
    """Normalize Braun RCC vaccine-expanded DTH TRB clonotypes."""
    if clonotypes.empty:
        return pd.DataFrame(columns=RCC_VACCINE_TCR_COLUMNS)

    raw = clonotypes.copy()
    for column in ("ClonotypeID", "Patient ID", "Phenotype"):
        if column not in raw:
            raw[column] = ""

    split = raw["ClonotypeID"].fillna("").astype(str).str.split(",", n=2, expand=True)
    for index in range(3):
        if index not in split:
            split[index] = ""

    normalized = pd.DataFrame(
        {
            "study_id": "rcc_pcv_braun_2025",
            "patient_id": raw["Patient ID"].fillna("").astype(str).str.strip(),
            "trbv": split[0].fillna("").astype(str).str.strip(),
            "trbj": split[1].fillna("").astype(str).str.strip(),
            "cdr3b": split[2].fillna("").astype(str).str.strip().str.upper(),
            "phenotype": raw["Phenotype"].fillna("").astype(str).str.strip(),
        }
    )
    return (
        normalized.loc[normalized["cdr3b"].ne(""), RCC_VACCINE_TCR_COLUMNS]
        .drop_duplicates()
        .sort_values(["patient_id", "phenotype", "cdr3b", "trbv", "trbj"], kind="stable")
        .reset_index(drop=True)
    )


def _pdac_timepoint_phase(timepoint: str) -> str:
    if timepoint in {"presurgery", "atezo"}:
        return "pre_vaccine"
    if timepoint.startswith(("pcv", "mFOL", "followup")):
        return "post_vaccine"
    return "unknown"


def _pdac_timepoint_sort_key(timepoint: str) -> tuple[int, int, str]:
    for prefix, order in _PDAC_TIMEPOINT_PREFIX_ORDER.items():
        if timepoint.startswith(prefix):
            suffix = timepoint.removeprefix(prefix)
            index = int(suffix or 0)
            return order, index, timepoint

    return 99, 0, timepoint
