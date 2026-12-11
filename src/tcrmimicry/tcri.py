"""TCRi ICB dataset and Zenodo archive inventory helpers."""

from __future__ import annotations

import json
import math
import re
import tarfile
from collections.abc import Mapping
from pathlib import Path

import pandas as pd

from tcrmimicry.scoring import edit_distance, edit_similarity

TCRI_ZENODO_RECORD_ID = "21723747"
TCRI_ZENODO_DOI = "10.5281/zenodo.21723747"
TCRI_ZENODO_RECORD_API = f"https://zenodo.org/api/records/{TCRI_ZENODO_RECORD_ID}"

TCRI_ZENODO_FILE_COLUMNS = (
    "record_id",
    "doi",
    "file_name",
    "size_bytes",
    "checksum",
    "download_url",
)

TCRI_ARCHIVE_FILE_COLUMNS = (
    "member_path",
    "member_name",
    "parent_dir",
    "size_bytes",
    "is_file",
    "gse176022_hint",
    "caushi_hint",
    "mana_hint",
    "vira_hint",
    "h5ad_hint",
    "figure4_hint",
    "nsclc_candidate_score",
)

TCRI_NSCLC_CANDIDATE_FILE_COLUMNS = (
    "priority_rank",
    *TCRI_ARCHIVE_FILE_COLUMNS,
)

TCRI_FIGURE4_CLONOTYPE_COLUMNS = (
    "source_member",
    "row_id",
    "patient_id",
    "cdr3_beta",
    "specificity",
    "specificity_group",
)

TCRI_FIGURE4_CELL_CONTEXT_COLUMNS = (
    "source_member",
    "figure4_row_id",
    "patient_id",
    "response",
    "relapse",
    "cdr3_beta",
    "figure4_specificity",
    "figure4_specificity_group",
    "h5ad_specificity",
    "h5ad_response_specific",
    "cell_id",
    "cell_type",
    "tcr_type",
    "mana_score_type",
    "mana_score",
    "clone_size",
    "trb_unique",
    "tissue",
    "tissue_type",
    "sample",
)

TCRI_FIGURE4_PATIENT_SUMMARY_COLUMNS = (
    "patient_id",
    "response",
    "relapse",
    "figure4_rows",
    "figure4_mana_rows",
    "figure4_viral_rows",
    "matched_figure4_rows",
    "matched_mana_rows",
    "matched_viral_rows",
    "matched_cells",
    "matched_mana_cells",
    "matched_viral_cells",
    "matched_fraction",
)

TCRI_ANTIGEN_CELL_TYPE_COMPOSITION_COLUMNS = (
    "patient_id",
    "response",
    "relapse",
    "specificity_group",
    "cell_type",
    "cell_count",
    "total_cell_count",
    "cell_fraction",
    "clone_count",
    "total_clone_count",
    "clone_fraction",
    "clone_normalized_fraction",
)

TCRI_ANTIGEN_CELL_TYPE_RESPONSE_SUMMARY_COLUMNS = (
    "response",
    "specificity_group",
    "cell_type",
    "patient_count",
    "cell_count",
    "clone_count",
    "mean_cell_fraction",
    "mean_clone_normalized_fraction",
)

TCRI_MANA_VIRAL_DISTANCE_COLUMNS = (
    "patient_id",
    "response",
    "relapse",
    "mana_figure4_row_id",
    "mana_cdr3_beta",
    "mana_cell_count",
    "has_viral_comparator",
    "viral_figure4_row_id",
    "viral_cdr3_beta",
    "viral_specificity",
    "viral_cell_count",
    "cdr3b_edit_distance",
    "cdr3b_edit_similarity",
)

TCRI_MANA_VIRAL_PATIENT_SUMMARY_COLUMNS = (
    "patient_id",
    "response",
    "relapse",
    "matched_mana_rows",
    "matched_viral_rows",
    "mana_rows_with_viral_comparator",
    "exact_beta_matches",
    "near_beta_matches",
    "min_nearest_cdr3b_edit_distance",
    "median_nearest_cdr3b_edit_distance",
    "mean_nearest_cdr3b_edit_distance",
    "fraction_mana_nearest_le2",
)

TCRI_MANA_VIRAL_DISTANCE_NULL_COLUMNS = (
    "iteration",
    "sampled_mana_rows",
    "min_nearest_cdr3b_edit_distance",
    "median_nearest_cdr3b_edit_distance",
    "mean_nearest_cdr3b_edit_distance",
    "fraction_mana_nearest_le2",
)

TCRI_MANA_VIRAL_DISTANCE_NULL_SUMMARY_COLUMNS = (
    "metric",
    "observed",
    "null_median",
    "null_p05",
    "null_p95",
    "p_null_lte_observed",
    "p_null_gte_observed",
)

TCRI_PUBLIC_VIRAL_OVERLAY_COLUMNS = (
    "patient_id",
    "response",
    "relapse",
    "figure4_row_id",
    "cdr3_beta",
    "figure4_specificity",
    "figure4_specificity_group",
    "cell_count",
    "public_viral_beta_neighbor_count",
    "nearest_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "viral_neighbor_status",
    "best_viral_cdr3b",
    "best_viral_source_record",
    "best_viral_antigen_species",
    "best_viral_epitope",
    "best_viral_hla",
    "best_viral_hla_annotated",
    "best_viral_vdjdb_score",
)

TCRI_PUBLIC_VIRAL_DIVERSITY_COLUMNS = (
    "patient_id",
    "response",
    "relapse",
    "figure4_specificity_group",
    "total_beta_chains",
    "total_cells",
    "exact_hla_annotated_beta_chains",
    "exact_hla_annotated_cells",
    "exact_hla_annotated_cell_fraction",
    "exact_hla_annotated_shannon_entropy",
    "exact_hla_annotated_effective_beta_chains",
    "exact_hla_annotated_top_cell_fraction",
)

TCRI_ALL_CELL_CLONE_COLUMNS = (
    "dataset_id",
    "patient_id",
    "response",
    "treatment",
    "cdr3_beta",
    "cell_count",
)

TCRI_ALL_CELL_PUBLIC_VIRAL_OVERLAY_COLUMNS = (
    "dataset_id",
    "patient_id",
    "response",
    "treatment",
    "cdr3_beta",
    "cell_count",
    "public_viral_beta_neighbor_count",
    "nearest_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "viral_neighbor_status",
    "best_viral_cdr3b",
    "best_viral_source_record",
    "best_viral_antigen_species",
    "best_viral_epitope",
    "best_viral_hla",
    "best_viral_hla_annotated",
    "best_viral_vdjdb_score",
)

TCRI_ALL_CELL_PUBLIC_VIRAL_SUMMARY_COLUMNS = (
    "dataset_id",
    "patient_id",
    "response",
    "treatment",
    "total_beta_chains",
    "total_cells",
    "public_viral_exact_beta_chains",
    "public_viral_exact_cells",
    "public_viral_exact_beta_chain_fraction",
    "public_viral_exact_cell_fraction",
    "public_viral_neighbor_beta_chains",
    "public_viral_neighbor_cells",
    "public_viral_neighbor_beta_chain_fraction",
    "public_viral_neighbor_cell_fraction",
    "overall_shannon_entropy",
    "overall_effective_beta_chains",
    "overall_top_cell_fraction",
    "public_viral_exact_shannon_entropy",
    "public_viral_exact_effective_beta_chains",
    "public_viral_exact_top_cell_fraction",
)

TCRI_ALL_CELL_RAREFIED_SUMMARY_COLUMNS = (
    "dataset_id",
    "patient_id",
    "response",
    "treatment",
    "rarefaction_depth",
    "total_cells",
    "total_beta_chains",
    "rarefied_beta_chains",
    "rarefied_public_viral_exact_beta_chains",
    "rarefied_public_viral_exact_beta_chain_fraction",
    "rarefied_public_viral_neighbor_beta_chains",
    "rarefied_public_viral_neighbor_beta_chain_fraction",
)

TCRI_ALL_CELL_RAREFIED_PREPOST_DELTA_COLUMNS = (
    "dataset_id",
    "patient_id",
    "response",
    "rarefaction_depth",
    "pre_total_cells",
    "post_total_cells",
    "pre_rarefied_beta_chains",
    "post_rarefied_beta_chains",
    "delta_rarefied_beta_chains",
    "pre_rarefied_public_viral_exact_beta_chains",
    "post_rarefied_public_viral_exact_beta_chains",
    "delta_rarefied_public_viral_exact_beta_chains",
    "pre_rarefied_public_viral_exact_beta_chain_fraction",
    "post_rarefied_public_viral_exact_beta_chain_fraction",
    "delta_rarefied_public_viral_exact_beta_chain_fraction",
    "pre_rarefied_public_viral_neighbor_beta_chain_fraction",
    "post_rarefied_public_viral_neighbor_beta_chain_fraction",
    "delta_rarefied_public_viral_neighbor_beta_chain_fraction",
)

TCRI_ALL_CELL_RAREFIED_PREPOST_RESPONSE_COLUMNS = (
    "dataset_id",
    "response",
    "rarefaction_depth",
    "patient_count",
    "median_delta_rarefied_beta_chains",
    "median_delta_rarefied_public_viral_exact_beta_chains",
    "median_pre_rarefied_public_viral_exact_beta_chain_fraction",
    "median_post_rarefied_public_viral_exact_beta_chain_fraction",
    "median_delta_rarefied_public_viral_exact_beta_chain_fraction",
    "median_pre_rarefied_public_viral_neighbor_beta_chain_fraction",
    "median_post_rarefied_public_viral_neighbor_beta_chain_fraction",
    "median_delta_rarefied_public_viral_neighbor_beta_chain_fraction",
)

TCRI_ALL_CELL_PREPOST_DELTA_COLUMNS = (
    "dataset_id",
    "patient_id",
    "response",
    "pre_total_cells",
    "post_total_cells",
    "delta_total_cells",
    "pre_total_beta_chains",
    "post_total_beta_chains",
    "delta_total_beta_chains",
    "pre_public_viral_exact_cell_fraction",
    "post_public_viral_exact_cell_fraction",
    "delta_public_viral_exact_cell_fraction",
    "pre_public_viral_exact_effective_beta_chains",
    "post_public_viral_exact_effective_beta_chains",
    "delta_public_viral_exact_effective_beta_chains",
    "pre_overall_effective_beta_chains",
    "post_overall_effective_beta_chains",
    "delta_overall_effective_beta_chains",
    "pre_overall_top_cell_fraction",
    "post_overall_top_cell_fraction",
    "delta_overall_top_cell_fraction",
)

TCRI_ALL_CELL_PREPOST_RESPONSE_SUMMARY_COLUMNS = (
    "dataset_id",
    "response",
    "patient_count",
    "median_delta_total_cells",
    "median_delta_total_beta_chains",
    "median_pre_public_viral_exact_cell_fraction",
    "median_post_public_viral_exact_cell_fraction",
    "median_delta_public_viral_exact_cell_fraction",
    "median_pre_public_viral_exact_effective_beta_chains",
    "median_post_public_viral_exact_effective_beta_chains",
    "median_delta_public_viral_exact_effective_beta_chains",
    "median_pre_overall_effective_beta_chains",
    "median_post_overall_effective_beta_chains",
    "median_delta_overall_effective_beta_chains",
    "median_pre_overall_top_cell_fraction",
    "median_post_overall_top_cell_fraction",
    "median_delta_overall_top_cell_fraction",
)

_TCRI_FIGURE4_H5AD_OBS_COLUMNS = tuple(
    column
    for column in TCRI_FIGURE4_CELL_CONTEXT_COLUMNS
    if column
    not in {
        "source_member",
        "figure4_row_id",
        "figure4_specificity",
        "figure4_specificity_group",
    }
)

TCRI_FIGURE4_MEMBER = "tcri_deposit/figure_4/figure_4.ipynb"
_FIGURE4_TRB_TABLE = re.compile(
    r'trb\s*=\s*"""(?P<table>.*?)"""\.splitlines',
    re.DOTALL,
)


def build_tcri_zenodo_file_manifest(record: Mapping[str, object]) -> pd.DataFrame:
    """Build a Zenodo file manifest from a record API payload."""
    rows = []
    metadata = _mapping(record.get("metadata"))
    for file_record in _list(record.get("files")):
        if not isinstance(file_record, Mapping):
            continue

        links = _mapping(file_record.get("links"))
        rows.append(
            {
                "record_id": _text(record.get("id")),
                "doi": _text(metadata.get("doi")),
                "file_name": _text(file_record.get("key")),
                "size_bytes": _int(file_record.get("size")),
                "checksum": _text(file_record.get("checksum")),
                "download_url": _text(links.get("self") or links.get("download")),
            }
        )

    if not rows:
        return pd.DataFrame(columns=TCRI_ZENODO_FILE_COLUMNS)

    return (
        pd.DataFrame(rows, columns=TCRI_ZENODO_FILE_COLUMNS)
        .sort_values(["file_name"])
        .reset_index(drop=True)
    )


def build_tcri_archive_inventory(archive: Path) -> pd.DataFrame:
    """Inventory members of a local TCRi Zenodo tarball."""
    rows = []
    with tarfile.open(archive, "r:*") as handle:
        for member in handle.getmembers():
            path = _text(member.name)
            member_path = Path(path)
            feature_hits = _path_feature_hits(path)
            rows.append(
                {
                    "member_path": path,
                    "member_name": member_path.name,
                    "parent_dir": _text(member_path.parent),
                    "size_bytes": _int(member.size),
                    "is_file": bool(member.isfile()),
                    **feature_hits,
                    "nsclc_candidate_score": _nsclc_candidate_score(feature_hits),
                }
            )

    if not rows:
        return pd.DataFrame(columns=TCRI_ARCHIVE_FILE_COLUMNS)

    return (
        pd.DataFrame(rows, columns=TCRI_ARCHIVE_FILE_COLUMNS)
        .sort_values(["nsclc_candidate_score", "member_path"], ascending=[False, True])
        .reset_index(drop=True)
    )


def build_tcri_nsclc_candidate_files(archive_files: pd.DataFrame) -> pd.DataFrame:
    """Rank likely NSCLC MANA/ViraFEST files from a TCRi archive inventory."""
    if archive_files.empty:
        return pd.DataFrame(columns=TCRI_NSCLC_CANDIDATE_FILE_COLUMNS)

    candidates = archive_files.loc[
        pd.to_numeric(archive_files["nsclc_candidate_score"], errors="coerce")
        .fillna(0)
        .gt(0)
        & archive_files["is_file"].astype(bool)
        & ~archive_files["member_name"].astype("string").fillna("").str.startswith("._")
    ].copy()
    if candidates.empty:
        return pd.DataFrame(columns=TCRI_NSCLC_CANDIDATE_FILE_COLUMNS)

    candidates = candidates.sort_values(
        ["nsclc_candidate_score", "size_bytes", "member_path"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    candidates["priority_rank"] = range(1, len(candidates) + 1)
    return candidates.loc[:, TCRI_NSCLC_CANDIDATE_FILE_COLUMNS]


def extract_tcri_figure4_clonotypes_from_archive(
    archive: Path,
    member: str = TCRI_FIGURE4_MEMBER,
) -> pd.DataFrame:
    """Extract the embedded NSCLC MANA/ViraFEST clonotype table from Figure 4."""
    with tarfile.open(archive, "r:*") as handle:
        notebook_file = handle.extractfile(member)
        if notebook_file is None:
            raise FileNotFoundError(f"Could not extract {member!r} from {archive}")
        notebook = json.load(notebook_file)

    clonotypes = extract_tcri_figure4_clonotypes(notebook)
    if clonotypes.empty:
        return clonotypes

    return clonotypes.assign(source_member=member).loc[
        :, TCRI_FIGURE4_CLONOTYPE_COLUMNS
    ]


def extract_tcri_figure4_clonotypes(
    notebook: Mapping[str, object],
) -> pd.DataFrame:
    """Extract Figure 4's tab-delimited TRB specificity table from a notebook."""
    text = "\n".join(
        _source_text(cell)
        for cell in _list(notebook.get("cells"))
        if isinstance(cell, Mapping)
    )
    match = _FIGURE4_TRB_TABLE.search(text)
    if match is None:
        return pd.DataFrame(columns=TCRI_FIGURE4_CLONOTYPE_COLUMNS)

    rows = []
    for row_id, line in enumerate(match.group("table").splitlines(), start=1):
        fields = line.strip().split("\t")
        if fields == [""]:
            continue
        if len(fields) != 3:
            raise ValueError(f"Malformed Figure 4 TRB row: {line!r}")
        patient_id, cdr3_beta, specificity = fields
        rows.append(
            {
                "source_member": "",
                "row_id": row_id,
                "patient_id": patient_id,
                "cdr3_beta": cdr3_beta,
                "specificity": specificity,
                "specificity_group": (
                    "Viral" if "viral" in specificity.lower() else specificity
                ),
            }
        )

    if not rows:
        return pd.DataFrame(columns=TCRI_FIGURE4_CLONOTYPE_COLUMNS)

    return pd.DataFrame(rows, columns=TCRI_FIGURE4_CLONOTYPE_COLUMNS)


def build_tcri_figure4_cell_context(
    figure4_clonotypes: pd.DataFrame,
    h5ad_obs: pd.DataFrame,
) -> pd.DataFrame:
    """Join Figure 4 MANA/ViraFEST beta chains to matching H5AD cells."""
    if figure4_clonotypes.empty or h5ad_obs.empty:
        return pd.DataFrame(columns=TCRI_FIGURE4_CELL_CONTEXT_COLUMNS)

    obs = _normalize_tcri_obs(h5ad_obs)
    joined = figure4_clonotypes.merge(
        obs,
        on=["patient_id", "cdr3_beta"],
        how="inner",
    )
    if joined.empty:
        return pd.DataFrame(columns=TCRI_FIGURE4_CELL_CONTEXT_COLUMNS)

    joined = joined.rename(
        columns={
            "row_id": "figure4_row_id",
            "specificity": "figure4_specificity",
            "specificity_group": "figure4_specificity_group",
        }
    )
    return (
        joined.loc[:, TCRI_FIGURE4_CELL_CONTEXT_COLUMNS]
        .sort_values(["patient_id", "figure4_row_id", "cell_id"])
        .reset_index(drop=True)
    )


def build_tcri_figure4_patient_summary(
    figure4_clonotypes: pd.DataFrame,
    cell_context: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize Figure 4 antigen-specific rows and matched cells by patient."""
    if figure4_clonotypes.empty:
        return pd.DataFrame(columns=TCRI_FIGURE4_PATIENT_SUMMARY_COLUMNS)

    rows = []
    for patient_id, patient_rows in figure4_clonotypes.groupby("patient_id", sort=True):
        patient_cells = cell_context.loc[
            cell_context["patient_id"].eq(patient_id)
        ].copy()
        response = _unique_text(patient_cells, "response")
        relapse = _unique_text(patient_cells, "relapse")
        matched_rows = (
            patient_cells.loc[
                :, ["figure4_row_id", "figure4_specificity_group"]
            ].drop_duplicates()
            if not patient_cells.empty
            else pd.DataFrame(
                columns=["figure4_row_id", "figure4_specificity_group"]
            )
        )
        row = {
            "patient_id": patient_id,
            "response": response,
            "relapse": relapse,
            "figure4_rows": len(patient_rows),
            "figure4_mana_rows": _count_group(patient_rows, "specificity_group", "MANA"),
            "figure4_viral_rows": _count_group(
                patient_rows,
                "specificity_group",
                "Viral",
            ),
            "matched_figure4_rows": len(matched_rows),
            "matched_mana_rows": _count_group(
                matched_rows,
                "figure4_specificity_group",
                "MANA",
            ),
            "matched_viral_rows": _count_group(
                matched_rows,
                "figure4_specificity_group",
                "Viral",
            ),
            "matched_cells": len(patient_cells),
            "matched_mana_cells": _count_group(
                patient_cells,
                "figure4_specificity_group",
                "MANA",
            ),
            "matched_viral_cells": _count_group(
                patient_cells,
                "figure4_specificity_group",
                "Viral",
            ),
        }
        row["matched_fraction"] = (
            row["matched_figure4_rows"] / row["figure4_rows"]
            if row["figure4_rows"]
            else 0.0
        )
        rows.append(row)

    return pd.DataFrame(rows, columns=TCRI_FIGURE4_PATIENT_SUMMARY_COLUMNS)


def build_tcri_antigen_cell_type_composition(
    cell_context: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize matched TCRi MANA/Viral H5AD cells by patient and cell type."""
    if cell_context.empty:
        return pd.DataFrame(columns=TCRI_ANTIGEN_CELL_TYPE_COMPOSITION_COLUMNS)

    data = cell_context.copy()
    required_columns = (
        "patient_id",
        "response",
        "relapse",
        "figure4_specificity_group",
        "figure4_row_id",
        "cell_type",
        "cell_id",
    )
    for column in required_columns:
        if column not in data:
            data[column] = ""
        data[column] = data[column].map(_text)

    data = data.rename(columns={"figure4_specificity_group": "specificity_group"})
    data = data.loc[
        data["patient_id"].ne("")
        & data["specificity_group"].ne("")
        & data["figure4_row_id"].ne("")
        & data["cell_type"].ne("")
    ].copy()
    if data.empty:
        return pd.DataFrame(columns=TCRI_ANTIGEN_CELL_TYPE_COMPOSITION_COLUMNS)

    key_columns = ["patient_id", "response", "relapse", "specificity_group"]
    group_columns = [*key_columns, "cell_type"]

    patient_groups = data.loc[:, key_columns].drop_duplicates().reset_index(drop=True)
    cell_types = pd.DataFrame({"cell_type": sorted(data["cell_type"].unique())})
    composition = patient_groups.merge(cell_types, how="cross")

    total_counts = (
        data.groupby(key_columns, sort=False)
        .agg(
            total_cell_count=("cell_id", "size"),
            total_clone_count=("figure4_row_id", "nunique"),
        )
        .reset_index()
    )
    cell_counts = (
        data.groupby(group_columns, sort=False)
        .agg(
            cell_count=("cell_id", "size"),
            clone_count=("figure4_row_id", "nunique"),
        )
        .reset_index()
    )

    clone_cell_counts = (
        data.groupby([*key_columns, "figure4_row_id", "cell_type"], sort=False)
        .size()
        .rename("clone_cell_count")
        .reset_index()
    )
    clone_totals = clone_cell_counts.groupby(
        [*key_columns, "figure4_row_id"],
        sort=False,
    )["clone_cell_count"].transform("sum")
    clone_cell_counts["clone_cell_fraction"] = (
        clone_cell_counts["clone_cell_count"] / clone_totals
    )
    clone_fraction_sums = (
        clone_cell_counts.groupby(group_columns, sort=False)["clone_cell_fraction"]
        .sum()
        .rename("clone_fraction_sum")
        .reset_index()
    )

    composition = (
        composition.merge(total_counts, on=key_columns, how="left")
        .merge(cell_counts, on=group_columns, how="left")
        .merge(clone_fraction_sums, on=group_columns, how="left")
    )
    for column in ("cell_count", "clone_count", "clone_fraction_sum"):
        composition[column] = composition[column].fillna(0)

    composition["cell_fraction"] = (
        composition["cell_count"] / composition["total_cell_count"]
    )
    composition["clone_fraction"] = (
        composition["clone_count"] / composition["total_clone_count"]
    )
    composition["clone_normalized_fraction"] = (
        composition["clone_fraction_sum"] / composition["total_clone_count"]
    )
    composition[["cell_count", "clone_count"]] = composition[
        ["cell_count", "clone_count"]
    ].astype(int)

    return (
        composition.loc[:, TCRI_ANTIGEN_CELL_TYPE_COMPOSITION_COLUMNS]
        .sort_values(
            ["patient_id", "specificity_group", "cell_type"],
            kind="stable",
        )
        .reset_index(drop=True)
    )


def build_tcri_antigen_cell_type_response_summary(
    composition: pd.DataFrame,
) -> pd.DataFrame:
    """Average TCRi cell-type composition across patients by response."""
    if composition.empty:
        return pd.DataFrame(columns=TCRI_ANTIGEN_CELL_TYPE_RESPONSE_SUMMARY_COLUMNS)

    data = composition.copy()
    for column in ("response", "specificity_group", "cell_type", "patient_id"):
        if column not in data:
            data[column] = ""
        data[column] = data[column].map(_text)
    for column in (
        "cell_count",
        "clone_count",
        "cell_fraction",
        "clone_normalized_fraction",
    ):
        if column not in data:
            data[column] = 0
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0)

    if data.empty:
        return pd.DataFrame(columns=TCRI_ANTIGEN_CELL_TYPE_RESPONSE_SUMMARY_COLUMNS)

    summary = (
        data.groupby(["response", "specificity_group", "cell_type"], sort=False)
        .agg(
            patient_count=("patient_id", "nunique"),
            cell_count=("cell_count", "sum"),
            clone_count=("clone_count", "sum"),
            mean_cell_fraction=("cell_fraction", "mean"),
            mean_clone_normalized_fraction=("clone_normalized_fraction", "mean"),
        )
        .reset_index()
    )
    return (
        summary.loc[:, TCRI_ANTIGEN_CELL_TYPE_RESPONSE_SUMMARY_COLUMNS]
        .sort_values(
            ["response", "specificity_group", "cell_type"],
            kind="stable",
        )
        .reset_index(drop=True)
    )


def build_tcri_mana_viral_distances(cell_context: pd.DataFrame) -> pd.DataFrame:
    """Find each Figure 4 MANA beta chain's nearest same-patient viral beta chain."""
    if cell_context.empty:
        return pd.DataFrame(columns=TCRI_MANA_VIRAL_DISTANCE_COLUMNS)

    clones = _figure4_clones_from_cell_context(cell_context)
    rows = []
    for patient_id, patient_clones in clones.groupby("patient_id", sort=True):
        mana = patient_clones.loc[
            patient_clones["figure4_specificity_group"].eq("MANA")
        ].copy()
        viral = patient_clones.loc[
            patient_clones["figure4_specificity_group"].eq("Viral")
        ].copy()
        for mana_row in mana.itertuples(index=False):
            row = {
                "patient_id": patient_id,
                "response": mana_row.response,
                "relapse": mana_row.relapse,
                "mana_figure4_row_id": int(mana_row.figure4_row_id),
                "mana_cdr3_beta": mana_row.cdr3_beta,
                "mana_cell_count": int(mana_row.cell_count),
                "has_viral_comparator": not viral.empty,
                "viral_figure4_row_id": "",
                "viral_cdr3_beta": "",
                "viral_specificity": "",
                "viral_cell_count": "",
                "cdr3b_edit_distance": "",
                "cdr3b_edit_similarity": "",
            }
            if not viral.empty:
                best = _nearest_viral_beta(str(mana_row.cdr3_beta), viral)
                row.update(best)
            rows.append(row)

    if not rows:
        return pd.DataFrame(columns=TCRI_MANA_VIRAL_DISTANCE_COLUMNS)

    return pd.DataFrame(rows, columns=TCRI_MANA_VIRAL_DISTANCE_COLUMNS).sort_values(
        ["patient_id", "mana_figure4_row_id"],
        ignore_index=True,
    )


def build_tcri_mana_viral_patient_summary(
    patient_summary: pd.DataFrame,
    distances: pd.DataFrame,
    near_distance: int = 2,
) -> pd.DataFrame:
    """Summarize within-patient MANA-to-viral beta-chain distances."""
    if patient_summary.empty:
        return pd.DataFrame(columns=TCRI_MANA_VIRAL_PATIENT_SUMMARY_COLUMNS)

    if near_distance < 0:
        raise ValueError("near_distance must be nonnegative.")

    distance_values = distances.copy()
    if not distance_values.empty:
        distance_values["cdr3b_edit_distance"] = pd.to_numeric(
            distance_values["cdr3b_edit_distance"],
            errors="coerce",
        )
        distance_values = distance_values.dropna(subset=["cdr3b_edit_distance"])

    rows = []
    for patient in patient_summary.itertuples(index=False):
        patient_distances = (
            distance_values.loc[distance_values["patient_id"].eq(patient.patient_id)]
            if not distance_values.empty
            else pd.DataFrame(columns=TCRI_MANA_VIRAL_DISTANCE_COLUMNS)
        )
        row = {
            "patient_id": patient.patient_id,
            "response": patient.response,
            "relapse": patient.relapse,
            "matched_mana_rows": int(patient.matched_mana_rows),
            "matched_viral_rows": int(patient.matched_viral_rows),
            "mana_rows_with_viral_comparator": len(patient_distances),
            "exact_beta_matches": _distance_count(patient_distances, 0),
            "near_beta_matches": _near_distance_count(
                patient_distances,
                near_distance,
            ),
            "min_nearest_cdr3b_edit_distance": "",
            "median_nearest_cdr3b_edit_distance": "",
            "mean_nearest_cdr3b_edit_distance": "",
            "fraction_mana_nearest_le2": 0.0,
        }
        if not patient_distances.empty:
            nearest = patient_distances["cdr3b_edit_distance"].astype(float)
            row.update(
                {
                    "min_nearest_cdr3b_edit_distance": int(nearest.min()),
                    "median_nearest_cdr3b_edit_distance": float(nearest.median()),
                    "mean_nearest_cdr3b_edit_distance": float(nearest.mean()),
                    "fraction_mana_nearest_le2": float(
                        nearest.le(near_distance).mean()
                    ),
                }
            )
        rows.append(row)

    return pd.DataFrame(rows, columns=TCRI_MANA_VIRAL_PATIENT_SUMMARY_COLUMNS)


def build_tcri_mana_viral_distance_null(
    cell_context: pd.DataFrame,
    iterations: int = 1000,
    random_seed: int = 1,
    near_distance: int = 2,
) -> pd.DataFrame:
    """Build a cross-patient viral beta-chain null for MANA nearest distances."""
    if iterations <= 0:
        raise ValueError("iterations must be positive.")
    if near_distance < 0:
        raise ValueError("near_distance must be nonnegative.")
    if cell_context.empty:
        return pd.DataFrame(columns=TCRI_MANA_VIRAL_DISTANCE_NULL_COLUMNS)

    clones = _figure4_clones_from_cell_context(cell_context)
    mana = clones.loc[clones["figure4_specificity_group"].eq("MANA")].copy()
    viral = clones.loc[clones["figure4_specificity_group"].eq("Viral")].copy()
    viral_counts = viral.groupby("patient_id").size().to_dict()
    mana = mana.loc[mana["patient_id"].isin(viral_counts)].reset_index(drop=True)
    if mana.empty or viral.empty:
        return pd.DataFrame(columns=TCRI_MANA_VIRAL_DISTANCE_NULL_COLUMNS)

    rows = []
    for iteration in range(iterations):
        distances = []
        for index, mana_row in enumerate(mana.itertuples(index=False)):
            viral_pool = viral.loc[viral["patient_id"].ne(mana_row.patient_id)]
            if viral_pool.empty:
                continue

            draw_count = int(viral_counts[mana_row.patient_id])
            sampled_viral = viral_pool.sample(
                n=draw_count,
                replace=draw_count > len(viral_pool),
                random_state=random_seed + iteration * len(mana) + index,
            )
            nearest = _nearest_viral_beta(str(mana_row.cdr3_beta), sampled_viral)
            distances.append(float(nearest["cdr3b_edit_distance"]))

        if distances:
            distance_series = pd.Series(distances, dtype=float)
            rows.append(
                {
                    "iteration": iteration,
                    "sampled_mana_rows": len(distances),
                    "min_nearest_cdr3b_edit_distance": int(distance_series.min()),
                    "median_nearest_cdr3b_edit_distance": float(
                        distance_series.median()
                    ),
                    "mean_nearest_cdr3b_edit_distance": float(distance_series.mean()),
                    "fraction_mana_nearest_le2": float(
                        distance_series.le(near_distance).mean()
                    ),
                }
            )

    if not rows:
        return pd.DataFrame(columns=TCRI_MANA_VIRAL_DISTANCE_NULL_COLUMNS)

    return pd.DataFrame(rows, columns=TCRI_MANA_VIRAL_DISTANCE_NULL_COLUMNS)


def build_tcri_mana_viral_distance_null_summary(
    distances: pd.DataFrame,
    distance_null: pd.DataFrame,
    near_distance: int = 2,
) -> pd.DataFrame:
    """Compare observed MANA-to-viral beta-chain distances with a null."""
    if near_distance < 0:
        raise ValueError("near_distance must be nonnegative.")
    if distances.empty or distance_null.empty:
        return pd.DataFrame(columns=TCRI_MANA_VIRAL_DISTANCE_NULL_SUMMARY_COLUMNS)

    distance_values = distances.copy()
    distance_values["cdr3b_edit_distance"] = pd.to_numeric(
        distance_values["cdr3b_edit_distance"],
        errors="coerce",
    )
    distance_values = distance_values.dropna(subset=["cdr3b_edit_distance"])
    if distance_values.empty:
        return pd.DataFrame(columns=TCRI_MANA_VIRAL_DISTANCE_NULL_SUMMARY_COLUMNS)

    nearest = distance_values["cdr3b_edit_distance"].astype(float)
    observed = {
        "min_nearest_cdr3b_edit_distance": float(nearest.min()),
        "median_nearest_cdr3b_edit_distance": float(nearest.median()),
        "mean_nearest_cdr3b_edit_distance": float(nearest.mean()),
        "fraction_mana_nearest_le2": float(nearest.le(near_distance).mean()),
    }

    rows = []
    for metric, observed_value in observed.items():
        null_values = pd.to_numeric(
            distance_null.get(metric),
            errors="coerce",
        ).dropna()
        if null_values.empty:
            continue
        rows.append(
            {
                "metric": metric,
                "observed": observed_value,
                "null_median": float(null_values.quantile(0.5)),
                "null_p05": float(null_values.quantile(0.05)),
                "null_p95": float(null_values.quantile(0.95)),
                "p_null_lte_observed": float(null_values.le(observed_value).mean()),
                "p_null_gte_observed": float(null_values.ge(observed_value).mean()),
            }
        )

    return pd.DataFrame(rows, columns=TCRI_MANA_VIRAL_DISTANCE_NULL_SUMMARY_COLUMNS)


def build_tcri_public_viral_overlay(
    cell_context: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    max_cdr3b_edit_distance: int = 3,
) -> pd.DataFrame:
    """Annotate TCRi MANA/Viral beta chains with nearby public viral references."""
    if max_cdr3b_edit_distance < 0:
        raise ValueError("max_cdr3b_edit_distance must be nonnegative.")
    if cell_context.empty or viral_tcrs.empty:
        return pd.DataFrame(columns=TCRI_PUBLIC_VIRAL_OVERLAY_COLUMNS)

    clones = _figure4_clones_from_cell_context(cell_context)
    viral = _prepare_tcri_public_viral_tcrs(viral_tcrs)
    if clones.empty or viral.empty:
        return pd.DataFrame(columns=TCRI_PUBLIC_VIRAL_OVERLAY_COLUMNS)

    viral_hits = _public_viral_hits_by_cdr3(
        clones["cdr3_beta"].unique(),
        viral,
        max_cdr3b_edit_distance,
    )

    rows = []
    for clone in clones.itertuples(index=False):
        hits = viral_hits.get(str(clone.cdr3_beta), [])
        row = {
            "patient_id": clone.patient_id,
            "response": clone.response,
            "relapse": clone.relapse,
            "figure4_row_id": int(clone.figure4_row_id),
            "cdr3_beta": clone.cdr3_beta,
            "figure4_specificity": clone.figure4_specificity,
            "figure4_specificity_group": clone.figure4_specificity_group,
            "cell_count": int(clone.cell_count),
            "public_viral_beta_neighbor_count": len(hits),
            "nearest_cdr3b_edit_distance": "",
            "best_cdr3b_edit_similarity": "",
            "viral_neighbor_status": "none",
            "best_viral_cdr3b": "",
            "best_viral_source_record": "",
            "best_viral_antigen_species": "",
            "best_viral_epitope": "",
            "best_viral_hla": "",
            "best_viral_hla_annotated": False,
            "best_viral_vdjdb_score": "",
        }
        if hits:
            best = hits[0]
            distance = int(best["nearest_cdr3b_edit_distance"])
            row.update(
                {
                    "nearest_cdr3b_edit_distance": distance,
                    "best_cdr3b_edit_similarity": float(
                        best["best_cdr3b_edit_similarity"]
                    ),
                    "viral_neighbor_status": "exact" if distance == 0 else "near",
                    "best_viral_cdr3b": best["viral_cdr3b"],
                    "best_viral_source_record": best["viral_source_record"],
                    "best_viral_antigen_species": best["viral_antigen_species"],
                    "best_viral_epitope": best["viral_epitope"],
                    "best_viral_hla": best["viral_hla"],
                    "best_viral_hla_annotated": bool(_text(best["viral_hla"])),
                    "best_viral_vdjdb_score": int(best["viral_vdjdb_score"]),
                }
            )
        rows.append(row)

    return pd.DataFrame(rows, columns=TCRI_PUBLIC_VIRAL_OVERLAY_COLUMNS).sort_values(
        ["patient_id", "figure4_row_id"],
        ignore_index=True,
    )


def build_tcri_public_viral_diversity(overlay: pd.DataFrame) -> pd.DataFrame:
    """Summarize cell burden and diversity of strict exact-HLA viral beta reuse."""
    if overlay.empty:
        return pd.DataFrame(columns=TCRI_PUBLIC_VIRAL_DIVERSITY_COLUMNS)

    data = overlay.copy()
    data["cell_count"] = pd.to_numeric(data["cell_count"], errors="coerce").fillna(0)
    if "best_viral_hla_annotated" not in data:
        data["best_viral_hla_annotated"] = False
    data["best_viral_hla_annotated"] = data["best_viral_hla_annotated"].map(_truthy)

    rows = []
    key_columns = ["patient_id", "response", "relapse", "figure4_specificity_group"]
    for key, group in data.groupby(key_columns, sort=True):
        strict = group.loc[
            group["viral_neighbor_status"].eq("exact")
            & group["best_viral_hla_annotated"]
        ].copy()
        total_cells = int(group["cell_count"].sum())
        strict_cells = pd.to_numeric(strict["cell_count"], errors="coerce").fillna(0)
        exact_cells = int(strict_cells.sum())
        entropy = _shannon_entropy(strict_cells.tolist())
        rows.append(
            {
                **dict(zip(key_columns, key)),
                "total_beta_chains": int(group.shape[0]),
                "total_cells": total_cells,
                "exact_hla_annotated_beta_chains": int(strict.shape[0]),
                "exact_hla_annotated_cells": exact_cells,
                "exact_hla_annotated_cell_fraction": (
                    exact_cells / total_cells if total_cells else 0.0
                ),
                "exact_hla_annotated_shannon_entropy": entropy,
                "exact_hla_annotated_effective_beta_chains": (
                    math.exp(entropy) if exact_cells else 0.0
                ),
                "exact_hla_annotated_top_cell_fraction": (
                    float(strict_cells.max() / exact_cells) if exact_cells else 0.0
                ),
            }
        )

    return pd.DataFrame(rows, columns=TCRI_PUBLIC_VIRAL_DIVERSITY_COLUMNS)


def build_tcri_all_cell_clones(
    h5ad_obs: pd.DataFrame,
    dataset_id: str,
) -> pd.DataFrame:
    """Collapse every measured TCRi cell to patient/timepoint CDR3b counts."""
    if h5ad_obs.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_CLONE_COLUMNS)

    patient_column = _first_present_column(h5ad_obs, ("patient_ID", "patient"))
    cdr3_beta_column = _first_present_column(h5ad_obs, ("trb", "TRB_aa_1"))
    data = pd.DataFrame(
        {
            "dataset_id": dataset_id,
            "patient_id": h5ad_obs[patient_column].map(_text),
            "response": h5ad_obs["response"].map(_text)
            if "response" in h5ad_obs
            else "",
            "treatment": h5ad_obs["treatment"].map(_text)
            if "treatment" in h5ad_obs
            else "",
            "cdr3_beta": h5ad_obs[cdr3_beta_column].map(_text),
        }
    )
    data = data.loc[data["patient_id"].ne("") & data["cdr3_beta"].ne("")].copy()
    if data.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_CLONE_COLUMNS)

    return (
        data.groupby(
            ["dataset_id", "patient_id", "response", "treatment", "cdr3_beta"],
            sort=True,
            observed=True,
            as_index=False,
        )
        .size()
        .rename(columns={"size": "cell_count"})
        .loc[:, TCRI_ALL_CELL_CLONE_COLUMNS]
    )


def build_tcri_all_cell_public_viral_overlay(
    all_cell_clones: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    max_cdr3b_edit_distance: int = 0,
) -> pd.DataFrame:
    """Annotate all measured TCRi beta chains with public viral beta references."""
    if max_cdr3b_edit_distance < 0:
        raise ValueError("max_cdr3b_edit_distance must be nonnegative.")
    if all_cell_clones.empty or viral_tcrs.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_PUBLIC_VIRAL_OVERLAY_COLUMNS)

    clones = all_cell_clones.copy()
    clones["cell_count"] = pd.to_numeric(
        clones["cell_count"],
        errors="coerce",
    ).fillna(0)
    viral = _prepare_tcri_public_viral_tcrs(viral_tcrs)
    if clones.empty or viral.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_PUBLIC_VIRAL_OVERLAY_COLUMNS)

    viral_hits = _public_viral_hits_by_cdr3(
        clones["cdr3_beta"].unique(),
        viral,
        max_cdr3b_edit_distance,
    )

    rows = []
    for clone in clones.itertuples(index=False):
        hits = viral_hits.get(str(clone.cdr3_beta), [])
        row = {
            "dataset_id": clone.dataset_id,
            "patient_id": clone.patient_id,
            "response": clone.response,
            "treatment": clone.treatment,
            "cdr3_beta": clone.cdr3_beta,
            "cell_count": int(clone.cell_count),
            "public_viral_beta_neighbor_count": len(hits),
            "nearest_cdr3b_edit_distance": "",
            "best_cdr3b_edit_similarity": "",
            "viral_neighbor_status": "none",
            "best_viral_cdr3b": "",
            "best_viral_source_record": "",
            "best_viral_antigen_species": "",
            "best_viral_epitope": "",
            "best_viral_hla": "",
            "best_viral_hla_annotated": False,
            "best_viral_vdjdb_score": "",
        }
        if hits:
            best = hits[0]
            distance = int(best["nearest_cdr3b_edit_distance"])
            row.update(
                {
                    "nearest_cdr3b_edit_distance": distance,
                    "best_cdr3b_edit_similarity": float(
                        best["best_cdr3b_edit_similarity"]
                    ),
                    "viral_neighbor_status": "exact" if distance == 0 else "near",
                    "best_viral_cdr3b": best["viral_cdr3b"],
                    "best_viral_source_record": best["viral_source_record"],
                    "best_viral_antigen_species": best["viral_antigen_species"],
                    "best_viral_epitope": best["viral_epitope"],
                    "best_viral_hla": best["viral_hla"],
                    "best_viral_hla_annotated": bool(_text(best["viral_hla"])),
                    "best_viral_vdjdb_score": int(best["viral_vdjdb_score"]),
                }
            )
        rows.append(row)

    return pd.DataFrame(
        rows,
        columns=TCRI_ALL_CELL_PUBLIC_VIRAL_OVERLAY_COLUMNS,
    ).sort_values(
        ["dataset_id", "patient_id", "treatment", "cdr3_beta"],
        ignore_index=True,
    )


def build_tcri_all_cell_public_viral_summary(
    overlay: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize public-viral beta burden and diversity per patient/timepoint."""
    if overlay.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_PUBLIC_VIRAL_SUMMARY_COLUMNS)

    data = overlay.copy()
    data["cell_count"] = pd.to_numeric(data["cell_count"], errors="coerce").fillna(0)
    data["is_exact"] = data["viral_neighbor_status"].eq("exact")
    data["is_neighbor"] = data["viral_neighbor_status"].isin(["exact", "near"])

    rows = []
    key_columns = ["dataset_id", "patient_id", "response", "treatment"]
    for key, group in data.groupby(key_columns, sort=True, observed=True):
        total_cells = float(group["cell_count"].sum())
        total_beta_chains = int(group.shape[0])
        exact = group.loc[group["is_exact"]]
        neighbor = group.loc[group["is_neighbor"]]
        exact_cells = float(exact["cell_count"].sum())
        neighbor_cells = float(neighbor["cell_count"].sum())
        overall_entropy = _shannon_entropy(group["cell_count"].astype(float).tolist())
        exact_entropy = _shannon_entropy(exact["cell_count"].astype(float).tolist())
        rows.append(
            {
                **dict(zip(key_columns, key)),
                "total_beta_chains": total_beta_chains,
                "total_cells": int(total_cells),
                "public_viral_exact_beta_chains": int(exact.shape[0]),
                "public_viral_exact_cells": int(exact_cells),
                "public_viral_exact_beta_chain_fraction": (
                    exact.shape[0] / total_beta_chains if total_beta_chains else 0.0
                ),
                "public_viral_exact_cell_fraction": (
                    exact_cells / total_cells if total_cells else 0.0
                ),
                "public_viral_neighbor_beta_chains": int(neighbor.shape[0]),
                "public_viral_neighbor_cells": int(neighbor_cells),
                "public_viral_neighbor_beta_chain_fraction": (
                    neighbor.shape[0] / total_beta_chains if total_beta_chains else 0.0
                ),
                "public_viral_neighbor_cell_fraction": (
                    neighbor_cells / total_cells if total_cells else 0.0
                ),
                "overall_shannon_entropy": overall_entropy,
                "overall_effective_beta_chains": math.exp(overall_entropy)
                if total_cells
                else 0.0,
                "overall_top_cell_fraction": (
                    float(group["cell_count"].max() / total_cells)
                    if total_cells
                    else 0.0
                ),
                "public_viral_exact_shannon_entropy": exact_entropy,
                "public_viral_exact_effective_beta_chains": math.exp(exact_entropy)
                if exact_cells
                else 0.0,
                "public_viral_exact_top_cell_fraction": (
                    float(exact["cell_count"].max() / exact_cells)
                    if exact_cells
                    else 0.0
                ),
            }
        )

    return pd.DataFrame(rows, columns=TCRI_ALL_CELL_PUBLIC_VIRAL_SUMMARY_COLUMNS)


def build_tcri_all_cell_rarefied_summary(
    overlay: pd.DataFrame,
    rarefaction_depth: int = 100,
) -> pd.DataFrame:
    """Summarize expected beta-chain richness in a fixed-size cell draw."""
    if rarefaction_depth <= 0:
        raise ValueError("rarefaction_depth must be positive.")
    if overlay.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_RAREFIED_SUMMARY_COLUMNS)

    data = overlay.copy()
    data["cell_count"] = pd.to_numeric(data["cell_count"], errors="coerce").fillna(0)
    data["is_exact"] = data["viral_neighbor_status"].eq("exact")
    data["is_neighbor"] = data["viral_neighbor_status"].isin(["exact", "near"])

    rows = []
    key_columns = ["dataset_id", "patient_id", "response", "treatment"]
    for key, group in data.groupby(key_columns, sort=True, observed=True):
        total_cells = int(group["cell_count"].sum())
        if total_cells < rarefaction_depth:
            continue

        rarefied_beta_chains = _rarefied_expected_clone_count(
            group["cell_count"],
            total_cells,
            rarefaction_depth,
        )
        rarefied_exact = _rarefied_expected_clone_count(
            group.loc[group["is_exact"], "cell_count"],
            total_cells,
            rarefaction_depth,
        )
        rarefied_neighbor = _rarefied_expected_clone_count(
            group.loc[group["is_neighbor"], "cell_count"],
            total_cells,
            rarefaction_depth,
        )
        rows.append(
            {
                **dict(zip(key_columns, key)),
                "rarefaction_depth": int(rarefaction_depth),
                "total_cells": total_cells,
                "total_beta_chains": int(group.shape[0]),
                "rarefied_beta_chains": rarefied_beta_chains,
                "rarefied_public_viral_exact_beta_chains": rarefied_exact,
                "rarefied_public_viral_exact_beta_chain_fraction": (
                    rarefied_exact / rarefied_beta_chains
                    if rarefied_beta_chains
                    else 0.0
                ),
                "rarefied_public_viral_neighbor_beta_chains": rarefied_neighbor,
                "rarefied_public_viral_neighbor_beta_chain_fraction": (
                    rarefied_neighbor / rarefied_beta_chains
                    if rarefied_beta_chains
                    else 0.0
                ),
            }
        )

    return pd.DataFrame(rows, columns=TCRI_ALL_CELL_RAREFIED_SUMMARY_COLUMNS)


def build_tcri_all_cell_rarefied_prepost_deltas(
    summary: pd.DataFrame,
) -> pd.DataFrame:
    """Compute rarefied post-minus-pre deltas for each ICB patient."""
    if summary.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_RAREFIED_PREPOST_DELTA_COLUMNS)

    metrics = (
        "total_cells",
        "rarefied_beta_chains",
        "rarefied_public_viral_exact_beta_chains",
        "rarefied_public_viral_exact_beta_chain_fraction",
        "rarefied_public_viral_neighbor_beta_chain_fraction",
    )
    key_columns = ["dataset_id", "patient_id", "response", "rarefaction_depth"]
    data = summary.copy()
    for column in (*key_columns[:-1], "treatment"):
        data[column] = data[column].fillna("").astype(str).str.strip()
    for column in ("rarefaction_depth", *metrics):
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0)

    pre = _tcri_prepost_metric_slice(data, "pre", metrics, key_columns)
    post = _tcri_prepost_metric_slice(data, "post", metrics, key_columns)
    paired = pre.merge(post, on=key_columns, how="inner")
    if paired.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_RAREFIED_PREPOST_DELTA_COLUMNS)

    for metric in metrics:
        paired[f"delta_{metric}"] = paired[f"post_{metric}"] - paired[f"pre_{metric}"]
    paired["rarefaction_depth"] = paired["rarefaction_depth"].astype(int)

    return (
        paired.sort_values(["dataset_id", "patient_id"], ignore_index=True)
        .loc[:, TCRI_ALL_CELL_RAREFIED_PREPOST_DELTA_COLUMNS]
        .reset_index(drop=True)
    )


def summarize_tcri_all_cell_rarefied_prepost_response(
    deltas: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize rarefied paired ICB deltas by dataset and response."""
    if deltas.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_RAREFIED_PREPOST_RESPONSE_COLUMNS)

    data = deltas.copy()
    for column in ("dataset_id", "response"):
        data[column] = data[column].fillna("").astype(str).str.strip()
    for column in TCRI_ALL_CELL_RAREFIED_PREPOST_DELTA_COLUMNS:
        if column not in ("dataset_id", "patient_id", "response"):
            data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0)

    rows = []
    for key, group in data.groupby(
        ["dataset_id", "response", "rarefaction_depth"],
        sort=True,
    ):
        rows.append(
            {
                "dataset_id": key[0],
                "response": key[1],
                "rarefaction_depth": int(key[2]),
                "patient_count": int(group["patient_id"].nunique()),
                "median_delta_rarefied_beta_chains": float(
                    group["delta_rarefied_beta_chains"].median()
                ),
                "median_delta_rarefied_public_viral_exact_beta_chains": float(
                    group["delta_rarefied_public_viral_exact_beta_chains"].median()
                ),
                "median_pre_rarefied_public_viral_exact_beta_chain_fraction": float(
                    group["pre_rarefied_public_viral_exact_beta_chain_fraction"].median()
                ),
                "median_post_rarefied_public_viral_exact_beta_chain_fraction": float(
                    group[
                        "post_rarefied_public_viral_exact_beta_chain_fraction"
                    ].median()
                ),
                "median_delta_rarefied_public_viral_exact_beta_chain_fraction": float(
                    group[
                        "delta_rarefied_public_viral_exact_beta_chain_fraction"
                    ].median()
                ),
                "median_pre_rarefied_public_viral_neighbor_beta_chain_fraction": float(
                    group[
                        "pre_rarefied_public_viral_neighbor_beta_chain_fraction"
                    ].median()
                ),
                "median_post_rarefied_public_viral_neighbor_beta_chain_fraction": float(
                    group[
                        "post_rarefied_public_viral_neighbor_beta_chain_fraction"
                    ].median()
                ),
                "median_delta_rarefied_public_viral_neighbor_beta_chain_fraction": float(
                    group[
                        "delta_rarefied_public_viral_neighbor_beta_chain_fraction"
                    ].median()
                ),
            }
        )

    return pd.DataFrame(rows, columns=TCRI_ALL_CELL_RAREFIED_PREPOST_RESPONSE_COLUMNS)


def build_tcri_all_cell_prepost_deltas(summary: pd.DataFrame) -> pd.DataFrame:
    """Compute post-minus-pre diversity deltas for each ICB patient."""
    if summary.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_PREPOST_DELTA_COLUMNS)

    metrics = (
        "total_cells",
        "total_beta_chains",
        "public_viral_exact_cell_fraction",
        "public_viral_exact_effective_beta_chains",
        "overall_effective_beta_chains",
        "overall_top_cell_fraction",
    )
    key_columns = ["dataset_id", "patient_id", "response"]
    data = summary.copy()
    for column in (*key_columns, "treatment"):
        data[column] = data[column].fillna("").astype(str).str.strip()
    for column in metrics:
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0)

    pre = _tcri_prepost_metric_slice(data, "pre", metrics)
    post = _tcri_prepost_metric_slice(data, "post", metrics)
    paired = pre.merge(post, on=key_columns, how="inner")
    if paired.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_PREPOST_DELTA_COLUMNS)

    for metric in metrics:
        paired[f"delta_{metric}"] = paired[f"post_{metric}"] - paired[f"pre_{metric}"]

    return (
        paired.sort_values(["dataset_id", "patient_id"], ignore_index=True)
        .loc[:, TCRI_ALL_CELL_PREPOST_DELTA_COLUMNS]
        .reset_index(drop=True)
    )


def summarize_tcri_all_cell_prepost_response(
    deltas: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize paired pre/post ICB deltas by dataset and response."""
    if deltas.empty:
        return pd.DataFrame(columns=TCRI_ALL_CELL_PREPOST_RESPONSE_SUMMARY_COLUMNS)

    data = deltas.copy()
    for column in ("dataset_id", "response"):
        data[column] = data[column].fillna("").astype(str).str.strip()

    metric_columns = [
        column
        for column in TCRI_ALL_CELL_PREPOST_DELTA_COLUMNS
        if column.startswith(("pre_", "post_", "delta_"))
    ]
    for column in metric_columns:
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0)

    rows = []
    for key, group in data.groupby(["dataset_id", "response"], sort=True):
        row = {
            "dataset_id": key[0],
            "response": key[1],
            "patient_count": int(group["patient_id"].nunique()),
        }
        for column in metric_columns:
            row[f"median_{column}"] = float(group[column].median())
        rows.append(row)

    return pd.DataFrame(
        rows,
        columns=TCRI_ALL_CELL_PREPOST_RESPONSE_SUMMARY_COLUMNS,
    )


def _tcri_prepost_metric_slice(
    summary: pd.DataFrame,
    treatment: str,
    metrics: tuple[str, ...],
    key_columns: list[str] | None = None,
) -> pd.DataFrame:
    key_columns = key_columns or ["dataset_id", "patient_id", "response"]
    return (
        summary.loc[summary["treatment"].eq(treatment)]
        .loc[:, [*key_columns, *metrics]]
        .rename(columns={metric: f"{treatment}_{metric}" for metric in metrics})
        .drop_duplicates(key_columns, keep="first")
    )


def _path_feature_hits(path: str) -> dict[str, bool]:
    text = path.lower()
    compact_text = text.replace("_", "").replace("-", "").replace(" ", "")
    if Path(text).name.startswith("._"):
        return {
            "gse176022_hint": False,
            "caushi_hint": False,
            "mana_hint": False,
            "vira_hint": False,
            "h5ad_hint": False,
            "figure4_hint": False,
        }

    return {
        "gse176022_hint": "gse176022" in text,
        "caushi_hint": "caushi" in text or "causchi" in text,
        "mana_hint": "mana" in text or "mpr" in text or "neoantigen" in text,
        "vira_hint": "vira" in text or "viral" in text,
        "h5ad_hint": text.endswith(".h5ad"),
        "figure4_hint": "figure4" in compact_text or "fig4" in compact_text,
    }


def _nsclc_candidate_score(feature_hits: Mapping[str, bool]) -> int:
    weights = {
        "gse176022_hint": 8,
        "caushi_hint": 8,
        "mana_hint": 4,
        "vira_hint": 4,
        "h5ad_hint": 3,
        "figure4_hint": 2,
    }
    return sum(weight for feature, weight in weights.items() if feature_hits[feature])


def _mapping(value: object) -> Mapping[str, object]:
    return value if isinstance(value, Mapping) else {}


def _list(value: object) -> list[object]:
    return value if isinstance(value, list) else []


def _source_text(cell: Mapping[str, object]) -> str:
    source = cell.get("source", "")
    if isinstance(source, list):
        return "".join(str(line) for line in source)
    return _text(source)


def _normalize_tcri_obs(obs: pd.DataFrame) -> pd.DataFrame:
    index_name = obs.index.name or "cell_id"
    normalized = obs.reset_index(names=index_name).rename(
        columns={
            index_name: "cell_id",
            "patient_ID": "patient_id",
            "TRB_aa_1": "cdr3_beta",
            "specificity": "h5ad_specificity",
            "response_specific": "h5ad_response_specific",
            "CellType": "cell_type",
            "TCRType": "tcr_type",
            "MANAscoreType": "mana_score_type",
            "MANAscore": "mana_score",
        }
    )
    for column in _TCRI_FIGURE4_H5AD_OBS_COLUMNS:
        if column not in normalized.columns:
            normalized[column] = ""
    return normalized.loc[:, _TCRI_FIGURE4_H5AD_OBS_COLUMNS]


def _unique_text(data: pd.DataFrame, column: str) -> str:
    if column not in data or data.empty:
        return ""
    values = sorted(_text(value) for value in data[column].dropna().unique())
    return ";".join(value for value in values if value)


def _count_group(data: pd.DataFrame, column: str, value: str) -> int:
    if column not in data:
        return 0
    return int(data[column].eq(value).sum())


def _truthy(value: object) -> bool:
    return str(value).strip().lower() in {"1", "true", "t", "yes", "y"}


def _shannon_entropy(counts: list[float]) -> float:
    total = sum(count for count in counts if count > 0)
    if total <= 0:
        return 0.0

    return -sum(
        (count / total) * math.log(count / total)
        for count in counts
        if count > 0
    )


def _rarefied_expected_clone_count(
    counts: pd.Series,
    total_cells: int,
    rarefaction_depth: int,
) -> float:
    return sum(
        _rarefied_presence_probability(total_cells, cell_count, rarefaction_depth)
        for cell_count in counts
    )


def _rarefied_presence_probability(
    population_size: int,
    clone_size: object,
    rarefaction_depth: int,
) -> float:
    clone_cells = _int(clone_size)
    if clone_cells <= 0 or rarefaction_depth <= 0:
        return 0.0
    if clone_cells > population_size - rarefaction_depth:
        return 1.0

    log_absent = (
        math.lgamma(population_size - clone_cells + 1)
        - math.lgamma(population_size - clone_cells - rarefaction_depth + 1)
        - math.lgamma(population_size + 1)
        + math.lgamma(population_size - rarefaction_depth + 1)
    )
    return 1.0 - math.exp(min(log_absent, 0.0))


def _figure4_clones_from_cell_context(cell_context: pd.DataFrame) -> pd.DataFrame:
    return (
        cell_context.groupby(
            [
                "patient_id",
                "response",
                "relapse",
                "figure4_row_id",
                "cdr3_beta",
                "figure4_specificity",
                "figure4_specificity_group",
            ],
            sort=False,
            as_index=False,
        )
        .agg(cell_count=("cell_id", "nunique"))
        .sort_values(["patient_id", "figure4_row_id"])
        .reset_index(drop=True)
    )


def _nearest_viral_beta(mana_cdr3_beta: str, viral: pd.DataFrame) -> dict[str, object]:
    distances = viral.assign(
        cdr3b_edit_distance=lambda df: [
            edit_distance(mana_cdr3_beta, str(cdr3_beta))
            for cdr3_beta in df["cdr3_beta"]
        ],
        cdr3b_edit_similarity=lambda df: [
            edit_similarity(mana_cdr3_beta, str(cdr3_beta))
            for cdr3_beta in df["cdr3_beta"]
        ],
    ).sort_values(
        ["cdr3b_edit_distance", "cell_count", "figure4_row_id"],
        ascending=[True, False, True],
    )
    nearest = distances.iloc[0]
    return {
        "viral_figure4_row_id": int(nearest["figure4_row_id"]),
        "viral_cdr3_beta": str(nearest["cdr3_beta"]),
        "viral_specificity": str(nearest["figure4_specificity"]),
        "viral_cell_count": int(nearest["cell_count"]),
        "cdr3b_edit_distance": int(nearest["cdr3b_edit_distance"]),
        "cdr3b_edit_similarity": float(nearest["cdr3b_edit_similarity"]),
    }


def _prepare_tcri_public_viral_tcrs(viral_tcrs: pd.DataFrame) -> pd.DataFrame:
    columns = (
        "source_record",
        "cdr3b",
        "epitope",
        "antigen_species",
        "hla",
        "vdjdb_score",
    )
    viral = viral_tcrs.copy()
    for column in columns:
        if column not in viral:
            viral[column] = ""

    viral = viral.rename(columns={column: f"viral_{column}" for column in columns})
    viral["viral_cdr3b"] = viral["viral_cdr3b"].map(_text)
    viral = viral.loc[viral["viral_cdr3b"].ne("")].copy()
    for column in (
        "viral_source_record",
        "viral_epitope",
        "viral_antigen_species",
        "viral_hla",
    ):
        viral[column] = viral[column].map(_text)
    viral["viral_vdjdb_score"] = (
        pd.to_numeric(viral["viral_vdjdb_score"], errors="coerce").fillna(0).astype(int)
    )
    return (
        viral.loc[
            :,
            [
                "viral_cdr3b",
                "viral_source_record",
                "viral_antigen_species",
                "viral_epitope",
                "viral_hla",
                "viral_vdjdb_score",
            ],
        ]
        .sort_values(
            ["viral_cdr3b", "viral_vdjdb_score", "viral_source_record"],
            ascending=[True, False, True],
            kind="stable",
        )
        .drop_duplicates("viral_cdr3b")
        .reset_index(drop=True)
    )


def _public_viral_hits_by_cdr3(
    cdr3_betas: pd.Series,
    viral: pd.DataFrame,
    max_cdr3b_edit_distance: int,
) -> dict[str, list[dict[str, object]]]:
    cdr3s = {_text(cdr3_beta) for cdr3_beta in cdr3_betas if _text(cdr3_beta)}
    cdr3s_by_deletion: dict[str, set[str]] = {}
    for cdr3_beta in cdr3s:
        for deleted in _deletion_variants(cdr3_beta, max_cdr3b_edit_distance):
            cdr3s_by_deletion.setdefault(deleted, set()).add(cdr3_beta)

    rows_by_cdr3: dict[str, list[dict[str, object]]] = {
        cdr3_beta: [] for cdr3_beta in cdr3s
    }
    for viral_row in viral.to_dict("records"):
        viral_cdr3b = str(viral_row["viral_cdr3b"])
        candidates = set()
        for deleted in _deletion_variants(viral_cdr3b, max_cdr3b_edit_distance):
            candidates.update(cdr3s_by_deletion.get(deleted, set()))

        for cdr3_beta in candidates:
            if abs(len(cdr3_beta) - len(viral_cdr3b)) > max_cdr3b_edit_distance:
                continue

            distance = _bounded_edit_distance(
                cdr3_beta,
                viral_cdr3b,
                max_cdr3b_edit_distance,
            )
            if distance > max_cdr3b_edit_distance:
                continue

            rows_by_cdr3[cdr3_beta].append(
                {
                    **viral_row,
                    "nearest_cdr3b_edit_distance": distance,
                    "best_cdr3b_edit_similarity": 1
                    - distance / max(len(cdr3_beta), len(viral_cdr3b)),
                }
            )

    return {
        cdr3_beta: sorted(
            rows,
            key=lambda row: (
                int(row["nearest_cdr3b_edit_distance"]),
                -int(row["viral_vdjdb_score"]),
                row["viral_antigen_species"],
                row["viral_epitope"],
                row["viral_source_record"],
            ),
        )
        for cdr3_beta, rows in rows_by_cdr3.items()
    }


def _deletion_variants(sequence: str, max_deletions: int) -> set[str]:
    variants = {sequence}
    frontier = {sequence}

    for _ in range(max_deletions):
        frontier = {
            candidate[:index] + candidate[index + 1 :]
            for candidate in frontier
            for index in range(len(candidate))
        }
        variants.update(frontier)

    return variants


def _bounded_edit_distance(left: str, right: str, maximum: int) -> int:
    if abs(len(left) - len(right)) > maximum:
        return maximum + 1
    if len(left) < len(right):
        left, right = right, left

    previous = list(range(len(right) + 1))
    for left_index, left_value in enumerate(left, start=1):
        current = [left_index]
        row_min = left_index
        for right_index, right_value in enumerate(right, start=1):
            value = min(
                previous[right_index] + 1,
                current[right_index - 1] + 1,
                previous[right_index - 1] + int(left_value != right_value),
            )
            current.append(value)
            row_min = min(row_min, value)
        if row_min > maximum:
            return maximum + 1
        previous = current

    return previous[-1]


def _distance_count(distances: pd.DataFrame, distance: int) -> int:
    if distances.empty:
        return 0
    return int(pd.to_numeric(distances["cdr3b_edit_distance"]).eq(distance).sum())


def _near_distance_count(distances: pd.DataFrame, near_distance: int) -> int:
    if distances.empty:
        return 0
    return int(pd.to_numeric(distances["cdr3b_edit_distance"]).le(near_distance).sum())


def _int(value: object) -> int:
    if not _text(value):
        return 0
    return int(float(value))


def _first_present_column(data: pd.DataFrame, candidates: tuple[str, ...]) -> str:
    for column in candidates:
        if column in data:
            return column
    raise KeyError(f"Missing any of expected columns: {', '.join(candidates)}")


def _text(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()
