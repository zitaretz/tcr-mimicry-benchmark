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
