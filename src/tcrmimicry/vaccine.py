"""Cancer-vaccine public-access summaries."""

from __future__ import annotations

import hashlib
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from tcrmimicry.duzagac import normalize_10x_vdj_contigs
from tcrmimicry.scoring import edit_distance
from tcrmimicry.tcr import normalize_cdr3, normalize_tcr_gene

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

PDAC_VACCINE_TCR_SAMPLE_COLUMNS = (
    "series_accession",
    "sample_accession",
    "patient_id",
    "timepoint",
    "phase",
    "contigs_file",
)

PDAC_VACCINE_PAIRED_TCR_COLUMNS = (
    "cell_id",
    "sample_accession",
    "patient_id",
    "timepoint",
    "phase",
    "barcode",
    "sample_clonotype_id",
    "raw_clonotype_id",
    "clonotype_frequency",
    "clonotype_proportion",
    "trav",
    "traj",
    "cdr3a",
    "trbv",
    "trbj",
    "cdr3b",
    "tra_umis",
    "trb_umis",
    "tra_reads",
    "trb_reads",
)

PDAC_VACCINE_TCR_SAMPLE_SUMMARY_COLUMNS = (
    "series_accession",
    "sample_accession",
    "patient_id",
    "timepoint",
    "phase",
    "paired_cell_count",
    "paired_clonotype_count",
    "paired_alpha_beta_count",
    "paired_beta_count",
    "top_clonotype_cell_count",
    "top_clonotype_cell_fraction",
)

PDAC_VACCINE_PREEXISTING_SUMMARY_COLUMNS = (
    "patient_id",
    "sample_accession",
    "timepoint",
    "post_paired_cell_count",
    "post_alpha_beta_count",
    "pre_vaccine_alpha_beta_count",
    "recalled_cell_count",
    "recalled_alpha_beta_count",
    "recalled_cell_fraction",
    "recalled_alpha_beta_fraction",
)

PDAC_VACCINE_VIRAL_TRAJECTORY_COLUMNS = (
    "patient_id",
    "sample_accession",
    "timepoint",
    "preexisting_status",
    "viral_beta_status",
    "alpha_beta_count",
    "paired_cell_count",
)

PDAC_VACCINE_RECALL_VIRAL_ENRICHMENT_COLUMNS = (
    "patient_id",
    "pre_vaccine_alpha_beta_count",
    "post_alpha_beta_count",
    "preexisting_alpha_beta_count",
    "not_seen_pre_alpha_beta_count",
    "preexisting_viral_beta_count",
    "preexisting_exact_count",
    "preexisting_one_edit_count",
    "not_seen_pre_viral_beta_count",
    "not_seen_pre_exact_count",
    "not_seen_pre_one_edit_count",
    "preexisting_viral_beta_fraction",
    "not_seen_pre_viral_beta_fraction",
    "log2_pseudocount_odds_ratio",
    "fisher_exact_odds_ratio",
    "fisher_exact_p_value",
)

PDAC_VACCINE_RECALL_VIRAL_EXPANSION_SENSITIVITY_COLUMNS = (
    "min_post_paired_cell_count",
    *PDAC_VACCINE_RECALL_VIRAL_ENRICHMENT_COLUMNS,
)

HNSCC_TG4050_PAIRED_TCR_COLUMNS = (
    "cell_id",
    "sample_accession",
    "gex_sample_accession",
    "barcode",
    "top_feature_name",
    "top_feature_count",
    "top_feature_fraction",
    "patient_id",
    "antigen_code",
    "feature_class",
    "sample_clonotype_id",
    "raw_clonotype_id",
    "clonotype_frequency",
    "clonotype_proportion",
    "trav",
    "traj",
    "cdr3a",
    "trbv",
    "trbj",
    "cdr3b",
    "tra_umis",
    "trb_umis",
    "tra_reads",
    "trb_reads",
)

HNSCC_TG4050_ANTIGEN_TCR_SUMMARY_COLUMNS = (
    "patient_id",
    "top_feature_name",
    "antigen_code",
    "feature_class",
    "paired_cell_count",
    "paired_clonotype_count",
    "paired_alpha_beta_count",
    "paired_beta_count",
    "top_clonotype_cell_count",
    "top_clonotype_cell_fraction",
    "median_top_feature_fraction",
)

HNSCC_TG4050_VIRAL_BETA_NEIGHBOR_COLUMNS = (
    "neighbor_id",
    "neighbor_rank",
    "patient_id",
    "top_feature_name",
    "antigen_code",
    "feature_class",
    "tg4050_cdr3a",
    "tg4050_trav",
    "tg4050_traj",
    "tg4050_cdr3b",
    "tg4050_trbv",
    "tg4050_trbj",
    "paired_cell_count",
    "viral_source_db",
    "viral_source_record",
    "viral_complex_id",
    "viral_epitope",
    "viral_antigen_species",
    "viral_hla",
    "viral_mhc_a",
    "viral_mhc_b",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "viral_vdjdb_score",
    "viral_reference",
    "cdr3b_match",
    "trbv_match",
    "trbj_match",
    "cdr3b_length_delta",
    "cdr3b_edit_distance",
    "cdr3b_edit_similarity",
)

HNSCC_TG4050_VIRAL_BETA_SUMMARY_COLUMNS = (
    "patient_id",
    "top_feature_name",
    "antigen_code",
    "feature_class",
    "alpha_beta_count",
    "paired_cell_count",
    "viral_neighbor_alpha_beta_count",
    "exact_cdr3b_alpha_beta_count",
    "one_edit_alpha_beta_count",
    "viral_neighbor_cell_count",
    "exact_cdr3b_cell_count",
    "one_edit_cell_count",
    "viral_neighbor_alpha_beta_fraction",
    "exact_cdr3b_alpha_beta_fraction",
    "one_edit_alpha_beta_fraction",
    "viral_neighbor_cell_fraction",
    "exact_cdr3b_cell_fraction",
    "one_edit_cell_fraction",
    "viral_species_count",
    "viral_species",
)

HNSCC_TG4050_EXACT_VIRAL_REPORT_COLUMNS = (
    "rank",
    "patient_id",
    "top_feature_name",
    "antigen_code",
    "feature_class",
    "alpha_beta_count",
    "paired_cell_count",
    "exact_cdr3b_alpha_beta_count",
    "exact_cdr3b_alpha_beta_fraction",
    "exact_cdr3b_cell_count",
    "exact_cdr3b_cell_fraction",
    "viral_species_count",
    "viral_species",
    "interpretation",
)

HNSCC_TG4050_NATURE_TETRAMER_COLUMNS = (
    "nature_patient_id",
    "nature_tetramer",
    "feature_class",
    "hla",
    "fig4g_cell_count",
    "fig4g_clonotype_count",
    "supplement_cell_count",
    "supplement_clonotype_count",
    "exact_peptide_public",
)

HNSCC_TG4050_EPITOPE_HLA_AUDIT_COLUMNS = (
    "patient_id",
    "top_feature_name",
    "antigen_code",
    "feature_class",
    "peptide_length",
    "paired_cell_count",
    "paired_alpha_beta_count",
    "geo_citeseq_feature_public",
    "geo_series_barcode_public",
    "exact_peptide_public",
    "exact_hla_public",
    "model_ready",
    "mapping_status",
    "evidence",
)

RCC_VACCINE_TCR_COLUMNS = (
    "study_id",
    "patient_id",
    "trbv",
    "trbj",
    "cdr3b",
    "phenotype",
)

RCC_VACCINE_VIRAL_BETA_NEIGHBOR_COLUMNS = (
    "neighbor_id",
    "neighbor_rank",
    "study_id",
    "patient_id",
    "phenotype",
    "rcc_cdr3b",
    "rcc_trbv",
    "rcc_trbj",
    "viral_source_db",
    "viral_source_record",
    "viral_complex_id",
    "viral_epitope",
    "viral_antigen_species",
    "viral_hla",
    "viral_mhc_a",
    "viral_mhc_b",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "viral_vdjdb_score",
    "viral_reference",
    "cdr3b_match",
    "trbv_match",
    "trbj_match",
    "cdr3b_length_delta",
    "cdr3b_edit_distance",
    "cdr3b_edit_similarity",
)

RCC_VACCINE_VIRAL_BETA_CHAIN_SUMMARY_COLUMNS = (
    "study_id",
    "patient_id",
    "phenotype",
    "cdr3b",
    "trbv",
    "trbj",
    "viral_beta_status",
    "viral_neighbor_count",
    "exact_cdr3b_neighbor_count",
    "one_edit_neighbor_count",
    "min_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "viral_species_count",
    "viral_species",
)

RCC_VACCINE_VIRAL_BETA_MATCHED_NULL_COLUMNS = (
    "comparison",
    "permutation",
    "chain_total",
    "exact_total",
    "one_edit_total",
    "viral_neighbor_total",
    "exact_fraction",
    "viral_neighbor_fraction",
    "same_trbj_length_sampled_total",
    "same_length_sampled_total",
    "global_sampled_total",
)

_PDAC_TITLE = re.compile(r"^CTMS(?P<patient>\d+)_(?P<timepoint>.+?)[-_](?P<assay>TCR|GEX)$")
_HNSCC_TG4050_FIG4G_TETRAMER = re.compile(
    r"^(?P<patient>HN\d+)_(?P<tetramer>Neo[A-Z]+|MVA|CMV|FLU)_(?P<hla>[AB]\d{4})$"
)
_HNSCC_TG4050_SUPP_TETRAMER = re.compile(
    r"^Pt\s+(?P<patient>HN\d+)\s+(?P<tetramer>Neo[A-Z]+|MVA|CMV|Flu)-Tet$"
)
_HNSCC_TG4050_ANTIGEN_CODE_LENGTH = re.compile(r"-(?P<length>\d+)$")
_PDAC_TIMEPOINT_PREFIX_ORDER = {
    "presurgery": 0,
    "atezo": 1,
    "pcv": 2,
    "mFOL": 3,
    "followup": 4,
}
_HNSCC_TG4050_VIRAL_FEATURES = {
    "CMV",
    "FLU",
    "MVA",
}


@dataclass(frozen=True)
class _ViralCdr3bDeleteLookup:
    rows_by_sequence: dict[str, pd.DataFrame]
    sequences_by_delete: dict[str, set[str]]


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


def build_pdac_vaccine_tcr_sample_manifest(
    sample_access: pd.DataFrame,
) -> pd.DataFrame:
    """Keep public autogene-cevumeran TCR contig files from GSE222011."""
    if sample_access.empty:
        return pd.DataFrame(columns=PDAC_VACCINE_TCR_SAMPLE_COLUMNS)

    manifest = sample_access.copy()
    for column in PDAC_SAMPLE_ACCESS_COLUMNS:
        if column not in manifest:
            manifest[column] = ""

    manifest["assay"] = manifest["assay"].fillna("").astype(str).str.strip()
    manifest["has_public_file"] = manifest["has_public_file"].map(_truthy)
    for column in (
        "series_accession",
        "sample_accession",
        "patient_id",
        "timepoint",
        "phase",
        "supplementary_filename",
    ):
        manifest[column] = manifest[column].fillna("").astype(str).str.strip()

    manifest = manifest.loc[
        manifest["assay"].eq("TCR")
        & manifest["has_public_file"]
        & manifest["sample_accession"].ne("")
    ].rename(columns={"supplementary_filename": "contigs_file"})

    return (
        manifest.loc[:, PDAC_VACCINE_TCR_SAMPLE_COLUMNS]
        .drop_duplicates()
        .sort_values(
            ["patient_id", "timepoint", "sample_accession"],
            key=_pdac_tcr_sample_sort_value,
            kind="stable",
        )
        .reset_index(drop=True)
    )


def build_pdac_vaccine_paired_tcrs(
    raw_dir: Path,
    sample_manifest: pd.DataFrame,
) -> pd.DataFrame:
    """Normalize public PDAC autogene-cevumeran 10x VDJ contigs."""
    pieces = []
    for sample in sample_manifest.to_dict("records"):
        contigs = pd.read_csv(_required_raw_path(raw_dir, sample["contigs_file"]))
        pieces.append(
            _normalize_pdac_vaccine_contigs(
                contigs=contigs,
                sample=sample,
            )
        )

    if not pieces:
        return pd.DataFrame(columns=PDAC_VACCINE_PAIRED_TCR_COLUMNS)

    return pd.concat(pieces, ignore_index=True).loc[:, PDAC_VACCINE_PAIRED_TCR_COLUMNS]


def summarize_pdac_vaccine_paired_tcrs(
    sample_manifest: pd.DataFrame,
    paired_tcrs: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize paired public PDAC TCR yield by timepoint."""
    rows = []
    paired_tcrs = paired_tcrs.reindex(columns=PDAC_VACCINE_PAIRED_TCR_COLUMNS)
    for sample in sample_manifest.to_dict("records"):
        pairs = paired_tcrs.loc[
            paired_tcrs["sample_accession"].eq(sample["sample_accession"])
        ]
        rows.append(
            {
                **{
                    column: sample[column]
                    for column in PDAC_VACCINE_TCR_SAMPLE_COLUMNS[:5]
                },
                "paired_cell_count": len(pairs),
                "paired_clonotype_count": pairs["raw_clonotype_id"].nunique(),
                "paired_alpha_beta_count": pairs[
                    ["cdr3a", "cdr3b", "trav", "traj", "trbv", "trbj"]
                ]
                .drop_duplicates()
                .shape[0],
                "paired_beta_count": pairs[["cdr3b", "trbv", "trbj"]]
                .drop_duplicates()
                .shape[0],
                "top_clonotype_cell_count": _top_clonotype_cell_count(pairs),
                "top_clonotype_cell_fraction": _top_clonotype_cell_fraction(pairs),
            }
        )

    return pd.DataFrame(rows, columns=PDAC_VACCINE_TCR_SAMPLE_SUMMARY_COLUMNS)


def build_pdac_vaccine_preexisting_clone_summary(
    paired_tcrs: pd.DataFrame,
) -> pd.DataFrame:
    """Count post-vaccine paired TCRs with exact alpha-beta evidence before vaccine."""
    if paired_tcrs.empty:
        return pd.DataFrame(columns=PDAC_VACCINE_PREEXISTING_SUMMARY_COLUMNS)

    tcrs = paired_tcrs.copy()
    for column in (
        "patient_id",
        "sample_accession",
        "timepoint",
        "phase",
        "cdr3a",
        "trav",
        "traj",
        "cdr3b",
        "trbv",
        "trbj",
    ):
        if column not in tcrs:
            tcrs[column] = ""
        tcrs[column] = tcrs[column].fillna("").astype(str).str.strip()

    key_columns = ("cdr3a", "trav", "traj", "cdr3b", "trbv", "trbj")
    complete = tcrs.loc[tcrs[list(key_columns)].ne("").all(axis=1)].copy()
    post_samples = complete.loc[complete["phase"].eq("post_vaccine")]
    if post_samples.empty:
        return pd.DataFrame(columns=PDAC_VACCINE_PREEXISTING_SUMMARY_COLUMNS)

    rows = []
    for (patient_id, sample_accession, timepoint), sample in post_samples.groupby(
        ["patient_id", "sample_accession", "timepoint"],
        sort=False,
    ):
        pre_keys = set(
            complete.loc[
                complete["patient_id"].eq(patient_id)
                & complete["phase"].eq("pre_vaccine"),
                key_columns,
            ].itertuples(index=False, name=None)
        )
        sample_keys = set(sample.loc[:, key_columns].itertuples(index=False, name=None))
        recalled = sample.loc[
            sample.loc[:, key_columns]
            .apply(tuple, axis=1)
            .isin(pre_keys)
        ]
        recalled_keys = sample_keys & pre_keys
        rows.append(
            _pdac_vaccine_preexisting_summary_row(
                patient_id=patient_id,
                sample_accession=sample_accession,
                timepoint=timepoint,
                post_paired_cell_count=len(sample),
                post_alpha_beta_count=len(sample_keys),
                pre_vaccine_alpha_beta_count=len(pre_keys),
                recalled_cell_count=len(recalled),
                recalled_alpha_beta_count=len(recalled_keys),
            )
        )

    return pd.DataFrame(rows, columns=PDAC_VACCINE_PREEXISTING_SUMMARY_COLUMNS)


def build_pdac_vaccine_viral_trajectory(
    paired_tcrs: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    max_cdr3b_edit_distance: int = 1,
) -> pd.DataFrame:
    """Score post-vaccine paired PDAC TCRs by pre-existence and viral beta status."""
    if max_cdr3b_edit_distance < 0:
        raise ValueError("max_cdr3b_edit_distance must be nonnegative.")

    alpha_betas = _pdac_vaccine_alpha_beta_clones(paired_tcrs)
    viral = _prepare_viral_tcrs_for_beta_screen(viral_tcrs)
    if alpha_betas.empty or viral.empty:
        return pd.DataFrame(columns=PDAC_VACCINE_VIRAL_TRAJECTORY_COLUMNS)

    key_columns = ("cdr3a", "trav", "traj", "cdr3b", "trbv", "trbj")
    preexisting = {
        patient_id: set(group.loc[:, key_columns].itertuples(index=False, name=None))
        for patient_id, group in alpha_betas.loc[alpha_betas["phase"].eq("pre_vaccine")].groupby(
            "patient_id", sort=False
        )
    }

    lookup = _build_cdr3b_delete_lookup(viral, max_cdr3b_edit_distance)
    distance_cache: dict[str, int | None] = {}
    rows = []
    for clone in alpha_betas.loc[alpha_betas["phase"].eq("post_vaccine")].itertuples(index=False):
        clone_key = tuple(getattr(clone, column) for column in key_columns)
        patient_preexisting = preexisting.get(clone.patient_id, set())
        distance = _nearest_cached_viral_cdr3b_distance(
            clone.cdr3b,
            lookup,
            max_cdr3b_edit_distance,
            distance_cache,
        )
        rows.append(
            {
                "patient_id": clone.patient_id,
                "sample_accession": clone.sample_accession,
                "timepoint": clone.timepoint,
                "preexisting_status": (
                    "preexisting" if clone_key in patient_preexisting else "not_seen_pre"
                ),
                "viral_beta_status": _rcc_viral_beta_status(distance),
                "paired_cell_count": clone.paired_cell_count,
            }
        )

    if not rows:
        return pd.DataFrame(columns=PDAC_VACCINE_VIRAL_TRAJECTORY_COLUMNS)

    trajectory = pd.DataFrame(rows)
    return (
        trajectory.groupby(
            [
                "patient_id",
                "sample_accession",
                "timepoint",
                "preexisting_status",
                "viral_beta_status",
            ],
            sort=False,
            as_index=False,
        )
        .agg(
            alpha_beta_count=("paired_cell_count", "size"),
            paired_cell_count=("paired_cell_count", "sum"),
        )
        .loc[:, PDAC_VACCINE_VIRAL_TRAJECTORY_COLUMNS]
    )


def build_pdac_vaccine_recall_viral_enrichment(
    paired_tcrs: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    max_cdr3b_edit_distance: int = 1,
    min_post_paired_cell_count: int = 1,
) -> pd.DataFrame:
    """Test whether pre-vaccine-recalled PDAC TCRs are viral-beta enriched."""
    if max_cdr3b_edit_distance < 0:
        raise ValueError("max_cdr3b_edit_distance must be nonnegative.")
    if min_post_paired_cell_count < 1:
        raise ValueError("min_post_paired_cell_count must be positive.")

    alpha_betas = _pdac_vaccine_alpha_beta_clones(paired_tcrs)
    viral = _prepare_viral_tcrs_for_beta_screen(viral_tcrs)
    if alpha_betas.empty or viral.empty:
        return pd.DataFrame(columns=PDAC_VACCINE_RECALL_VIRAL_ENRICHMENT_COLUMNS)

    key_columns = ("cdr3a", "trav", "traj", "cdr3b", "trbv", "trbj")
    post = alpha_betas.loc[alpha_betas["phase"].eq("post_vaccine")]
    if post.empty:
        return pd.DataFrame(columns=PDAC_VACCINE_RECALL_VIRAL_ENRICHMENT_COLUMNS)

    post_counts = (
        post.groupby(["patient_id", *key_columns], sort=False)["paired_cell_count"]
        .sum()
        .rename("post_paired_cell_count")
        .reset_index()
    )
    eligible = post_counts.loc[
        post_counts["post_paired_cell_count"].ge(min_post_paired_cell_count)
    ]
    if eligible.empty:
        return pd.DataFrame(columns=PDAC_VACCINE_RECALL_VIRAL_ENRICHMENT_COLUMNS)

    post = post.merge(
        eligible.loc[:, ["patient_id", *key_columns]],
        on=["patient_id", *key_columns],
        how="inner",
    )

    lookup = _build_cdr3b_delete_lookup(viral, max_cdr3b_edit_distance)
    distance_cache: dict[str, int | None] = {}
    rows = []
    for patient_id, patient_post in post.groupby("patient_id", sort=False):
        patient_pre = alpha_betas.loc[
            alpha_betas["patient_id"].eq(patient_id)
            & alpha_betas["phase"].eq("pre_vaccine")
        ]
        if patient_pre.empty:
            continue

        pre_keys = set(patient_pre.loc[:, key_columns].itertuples(index=False, name=None))
        patient_post = patient_post.drop_duplicates([*key_columns]).copy()
        patient_post["preexisting"] = (
            patient_post.loc[:, key_columns].apply(tuple, axis=1).isin(pre_keys)
        )
        patient_post["viral_beta_status"] = patient_post["cdr3b"].map(
            lambda cdr3b: _rcc_viral_beta_status(
                _nearest_cached_viral_cdr3b_distance(
                    cdr3b,
                    lookup,
                    max_cdr3b_edit_distance,
                    distance_cache,
                )
            )
        )
        rows.append(
            _pdac_vaccine_recall_viral_enrichment_row(
                patient_id=patient_id,
                pre_vaccine_alpha_beta_count=len(pre_keys),
                clones=patient_post,
            )
        )

    return pd.DataFrame(rows, columns=PDAC_VACCINE_RECALL_VIRAL_ENRICHMENT_COLUMNS)


def build_pdac_vaccine_recall_viral_expansion_sensitivity(
    paired_tcrs: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    min_post_paired_cell_counts: tuple[int, ...] = (1, 2, 5, 10, 20, 50, 100),
    max_cdr3b_edit_distance: int = 1,
) -> pd.DataFrame:
    """Sweep post-vaccine clone-size cutoffs for PDAC recall viral enrichment."""
    rows = []
    for min_count in min_post_paired_cell_counts:
        enrichment = build_pdac_vaccine_recall_viral_enrichment(
            paired_tcrs=paired_tcrs,
            viral_tcrs=viral_tcrs,
            max_cdr3b_edit_distance=max_cdr3b_edit_distance,
            min_post_paired_cell_count=min_count,
        )
        for row in enrichment.to_dict("records"):
            rows.append(
                {
                    "min_post_paired_cell_count": min_count,
                    **row,
                }
            )

    return pd.DataFrame(
        rows,
        columns=PDAC_VACCINE_RECALL_VIRAL_EXPANSION_SENSITIVITY_COLUMNS,
    )


def build_hnscc_tg4050_paired_tcrs(
    raw_dir: Path,
    sample_accession: str = "GSM9651079",
    gex_sample_accession: str = "GSM9651077",
) -> pd.DataFrame:
    """Normalize public TG4050 scTCR cells with their top tetramer tag."""
    contigs = pd.read_csv(
        _required_raw_path(
            raw_dir,
            f"{sample_accession}_SCTCR_filtered_contig_annotations.csv.gz",
        )
    )
    paired = normalize_10x_vdj_contigs(
        contigs=contigs,
        clonotypes=_pdac_clonotype_table_from_contigs(contigs),
        sample={
            "sample_accession": sample_accession,
            "gex_sample_accession": gex_sample_accession,
            "patient_id": "",
            "ls_status": "",
            "sort_type": "",
            "epitope_id": "",
        },
    )
    if paired.empty:
        return pd.DataFrame(columns=HNSCC_TG4050_PAIRED_TCR_COLUMNS)

    top_features = _read_hnscc_tg4050_top_features(raw_dir, gex_sample_accession)
    paired = (
        paired.drop(columns=["patient_id", "ls_status", "sort_type", "epitope_id"])
        .merge(top_features, on="barcode", how="inner")
        .sort_values(
            ["top_feature_name", "raw_clonotype_id", "barcode"],
            ignore_index=True,
        )
    )
    return paired.loc[:, HNSCC_TG4050_PAIRED_TCR_COLUMNS]


def summarize_hnscc_tg4050_antigen_tcrs(
    paired_tcrs: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize paired TG4050 TCR yield by top tetramer tag."""
    if paired_tcrs.empty:
        return pd.DataFrame(columns=HNSCC_TG4050_ANTIGEN_TCR_SUMMARY_COLUMNS)

    tcrs = paired_tcrs.reindex(columns=HNSCC_TG4050_PAIRED_TCR_COLUMNS).fillna("")
    rows = []
    for keys, group in tcrs.groupby(
        ["patient_id", "top_feature_name", "antigen_code", "feature_class"],
        sort=True,
    ):
        patient_id, top_feature_name, antigen_code, feature_class = keys
        paired_cell_count = len(group)
        top_clonotype_count = int(group["raw_clonotype_id"].value_counts().max())
        rows.append(
            {
                "patient_id": patient_id,
                "top_feature_name": top_feature_name,
                "antigen_code": antigen_code,
                "feature_class": feature_class,
                "paired_cell_count": paired_cell_count,
                "paired_clonotype_count": group["raw_clonotype_id"].nunique(),
                "paired_alpha_beta_count": group[
                    ["cdr3a", "trav", "traj", "cdr3b", "trbv", "trbj"]
                ]
                .drop_duplicates()
                .shape[0],
                "paired_beta_count": group[["cdr3b", "trbv", "trbj"]]
                .drop_duplicates()
                .shape[0],
                "top_clonotype_cell_count": top_clonotype_count,
                "top_clonotype_cell_fraction": top_clonotype_count
                / paired_cell_count,
                "median_top_feature_fraction": float(
                    pd.to_numeric(
                        group["top_feature_fraction"],
                        errors="coerce",
                    ).median()
                ),
            }
        )

    return pd.DataFrame(rows, columns=HNSCC_TG4050_ANTIGEN_TCR_SUMMARY_COLUMNS)


def build_hnscc_tg4050_viral_beta_neighbors(
    paired_tcrs: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    max_cdr3b_edit_distance: int = 1,
    neighbors_per_tcr: int = 25,
) -> pd.DataFrame:
    """Find exact and one-edit public viral beta-chain neighbors for TG4050 TCRs."""
    if max_cdr3b_edit_distance < 0:
        raise ValueError("max_cdr3b_edit_distance must be nonnegative.")
    if neighbors_per_tcr <= 0:
        raise ValueError("neighbors_per_tcr must be positive.")

    hnscc = _prepare_hnscc_tg4050_tcrs(paired_tcrs)
    viral = _prepare_viral_tcrs_for_beta_screen(viral_tcrs)
    if hnscc.empty or viral.empty:
        return pd.DataFrame(columns=HNSCC_TG4050_VIRAL_BETA_NEIGHBOR_COLUMNS)

    lookup = _build_cdr3b_delete_lookup(viral, max_cdr3b_edit_distance)

    rows = []
    for tcr_row in hnscc.to_dict("records"):
        neighbors = _nearest_viral_cdr3b_neighbors(
            tcr_row["tg4050_cdr3b"],
            lookup,
            max_cdr3b_edit_distance,
        )
        neighbor_rows = sorted(
            (
                _hnscc_tg4050_viral_neighbor_row(
                    tcr_row,
                    viral_row,
                    neighbor_rank=0,
                )
                for viral_row in neighbors
            ),
            key=_rcc_vaccine_viral_neighbor_sort_key,
        )[:neighbors_per_tcr]
        for neighbor_rank, row in enumerate(neighbor_rows, start=1):
            rows.append(
                {
                    **row,
                    "neighbor_rank": neighbor_rank,
                }
            )

    if not rows:
        return pd.DataFrame(columns=HNSCC_TG4050_VIRAL_BETA_NEIGHBOR_COLUMNS)

    return pd.DataFrame(rows, columns=HNSCC_TG4050_VIRAL_BETA_NEIGHBOR_COLUMNS)


def summarize_hnscc_tg4050_viral_beta_neighbors(
    paired_tcrs: pd.DataFrame,
    viral_neighbors: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize public viral beta-chain neighbors by TG4050 top tetramer tag."""
    tcrs = _prepare_hnscc_tg4050_tcrs(paired_tcrs)
    if tcrs.empty:
        return pd.DataFrame(columns=HNSCC_TG4050_VIRAL_BETA_SUMMARY_COLUMNS)

    score_columns = (
        "min_cdr3b_edit_distance",
        "best_cdr3b_edit_similarity",
        "viral_species_count",
        "viral_species",
    )
    scored = tcrs.copy()
    scored["min_cdr3b_edit_distance"] = pd.NA
    scored["best_cdr3b_edit_similarity"] = 0.0
    scored["viral_species_count"] = 0
    scored["viral_species"] = ""

    clone_keys = [
        "patient_id",
        "top_feature_name",
        "antigen_code",
        "feature_class",
        "tg4050_cdr3a",
        "tg4050_trav",
        "tg4050_traj",
        "tg4050_cdr3b",
        "tg4050_trbv",
        "tg4050_trbj",
    ]
    if not viral_neighbors.empty:
        neighbors = viral_neighbors.copy()
        for column in (*clone_keys, "viral_antigen_species"):
            if column not in neighbors:
                neighbors[column] = ""
            neighbors[column] = neighbors[column].fillna("").astype(str).str.strip()
        for column in ("cdr3b_edit_distance", "cdr3b_edit_similarity"):
            if column not in neighbors:
                neighbors[column] = pd.NA
            neighbors[column] = pd.to_numeric(neighbors[column], errors="coerce")

        stats = (
            neighbors.groupby(clone_keys, sort=False)
            .apply(_hnscc_tg4050_neighbor_summary, include_groups=False)
            .reset_index()
        )
        scored = scored.merge(
            stats,
            on=clone_keys,
            how="left",
            suffixes=("", "_observed"),
        )
        for column in score_columns:
            scored[column] = scored[f"{column}_observed"].fillna(scored[column])
            scored = scored.drop(columns=f"{column}_observed")

    scored["viral_beta_status"] = scored["min_cdr3b_edit_distance"].map(
        _rcc_viral_beta_status
    )

    rows = []
    for keys, group in scored.groupby(
        ["patient_id", "top_feature_name", "antigen_code", "feature_class"],
        sort=True,
    ):
        patient_id, top_feature_name, antigen_code, feature_class = keys
        exact = group["viral_beta_status"].eq("exact")
        one_edit = group["viral_beta_status"].eq("one_edit")
        neighbor = exact | one_edit
        total_cell_count = int(group["paired_cell_count"].sum())
        exact_cell_count = int(group.loc[exact, "paired_cell_count"].sum())
        one_edit_cell_count = int(group.loc[one_edit, "paired_cell_count"].sum())
        species = sorted(
            {
                species
                for value in group["viral_species"].fillna("").astype(str)
                for species in value.split(";")
                if species
            }
        )
        rows.append(
            {
                "patient_id": patient_id,
                "top_feature_name": top_feature_name,
                "antigen_code": antigen_code,
                "feature_class": feature_class,
                "alpha_beta_count": int(group.shape[0]),
                "paired_cell_count": total_cell_count,
                "viral_neighbor_alpha_beta_count": int(neighbor.sum()),
                "exact_cdr3b_alpha_beta_count": int(exact.sum()),
                "one_edit_alpha_beta_count": int(one_edit.sum()),
                "viral_neighbor_cell_count": exact_cell_count + one_edit_cell_count,
                "exact_cdr3b_cell_count": exact_cell_count,
                "one_edit_cell_count": one_edit_cell_count,
                "viral_neighbor_alpha_beta_fraction": float(neighbor.mean()),
                "exact_cdr3b_alpha_beta_fraction": float(exact.mean()),
                "one_edit_alpha_beta_fraction": float(one_edit.mean()),
                "viral_neighbor_cell_fraction": (
                    (exact_cell_count + one_edit_cell_count) / total_cell_count
                    if total_cell_count
                    else float("nan")
                ),
                "exact_cdr3b_cell_fraction": (
                    exact_cell_count / total_cell_count
                    if total_cell_count
                    else float("nan")
                ),
                "one_edit_cell_fraction": (
                    one_edit_cell_count / total_cell_count
                    if total_cell_count
                    else float("nan")
                ),
                "viral_species_count": len(species),
                "viral_species": ";".join(species),
            }
        )

    return pd.DataFrame(rows, columns=HNSCC_TG4050_VIRAL_BETA_SUMMARY_COLUMNS)


def build_hnscc_tg4050_exact_viral_report(summary: pd.DataFrame) -> pd.DataFrame:
    """Rank TG4050 pMHC tags by exact public viral beta-chain reuse."""
    if summary.empty:
        return pd.DataFrame(columns=HNSCC_TG4050_EXACT_VIRAL_REPORT_COLUMNS)

    report = summary.copy()
    for column in ("patient_id", "top_feature_name", "antigen_code", "feature_class"):
        if column not in report:
            report[column] = ""
        report[column] = report[column].fillna("").astype(str).str.strip()
    for column in (
        "alpha_beta_count",
        "paired_cell_count",
        "exact_cdr3b_alpha_beta_count",
        "exact_cdr3b_cell_count",
        "viral_species_count",
    ):
        if column not in report:
            report[column] = 0
        report[column] = pd.to_numeric(report[column], errors="coerce").fillna(
            0
        ).astype(int)
    for column in ("viral_species",):
        if column not in report:
            report[column] = ""
        report[column] = report[column].fillna("").astype(str).str.strip()

    report["exact_cdr3b_alpha_beta_fraction"] = (
        report["exact_cdr3b_alpha_beta_count"] / report["alpha_beta_count"]
    ).where(report["alpha_beta_count"].gt(0), 0.0)
    report["exact_cdr3b_cell_fraction"] = (
        report["exact_cdr3b_cell_count"] / report["paired_cell_count"]
    ).where(report["paired_cell_count"].gt(0), 0.0)
    report["interpretation"] = [
        _hnscc_tg4050_exact_interpretation(row)
        for row in report.to_dict("records")
    ]
    report = report.sort_values(
        [
            "feature_class",
            "exact_cdr3b_alpha_beta_count",
            "exact_cdr3b_alpha_beta_fraction",
            "top_feature_name",
        ],
        ascending=[True, False, False, True],
        key=_hnscc_tg4050_report_sort_key,
    ).reset_index(drop=True)
    report["rank"] = report.index + 1

    return report.loc[:, HNSCC_TG4050_EXACT_VIRAL_REPORT_COLUMNS]


def build_hnscc_tg4050_nature_tetramer_map(
    fig4g: pd.DataFrame,
    clonotypes: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize Nature-source tetramer labels with public HLA suffixes."""
    fig_rows = _parse_hnscc_tg4050_fig4g_tetramers(fig4g)
    supp_rows = _parse_hnscc_tg4050_supplement_tetramers(clonotypes)
    if fig_rows.empty and supp_rows.empty:
        return pd.DataFrame(columns=HNSCC_TG4050_NATURE_TETRAMER_COLUMNS)

    keys = ["nature_patient_id", "nature_tetramer", "feature_class"]
    rows = []
    fig_by_key = {
        tuple(row[key] for key in keys): row
        for row in fig_rows.to_dict("records")
    }
    supp_by_key = {
        tuple(row[key] for key in keys): row
        for row in supp_rows.to_dict("records")
    }
    for key in sorted(set(fig_by_key) | set(supp_by_key)):
        fig_row = fig_by_key.get(key, {})
        supp_row = supp_by_key.get(key, {})
        patient_id, tetramer, feature_class = key
        rows.append(
            {
                "nature_patient_id": patient_id,
                "nature_tetramer": tetramer,
                "feature_class": feature_class,
                "hla": fig_row.get("hla", ""),
                "fig4g_cell_count": int(fig_row.get("fig4g_cell_count", 0)),
                "fig4g_clonotype_count": int(
                    fig_row.get("fig4g_clonotype_count", 0)
                ),
                "supplement_cell_count": int(
                    supp_row.get("supplement_cell_count", 0)
                ),
                "supplement_clonotype_count": int(
                    supp_row.get("supplement_clonotype_count", 0)
                ),
                "exact_peptide_public": False,
            }
        )

    return pd.DataFrame(rows, columns=HNSCC_TG4050_NATURE_TETRAMER_COLUMNS)


def build_hnscc_tg4050_epitope_hla_audit(
    antigen_summary: pd.DataFrame,
    feature_reference: pd.DataFrame,
) -> pd.DataFrame:
    """Audit whether public TG4050 CITE-seq tags contain exact pMHC inputs."""
    if antigen_summary.empty:
        return pd.DataFrame(columns=HNSCC_TG4050_EPITOPE_HLA_AUDIT_COLUMNS)

    compact_reference = set(
        feature_reference.get("feature_reference_name", pd.Series(dtype=str))
        .dropna()
        .astype(str)
    )
    summary = antigen_summary.sort_values(
        ["feature_class", "patient_id", "top_feature_name"],
    )

    rows = [
        _hnscc_tg4050_epitope_hla_audit_row(row, compact_reference)
        for row in summary.to_dict("records")
    ]
    return pd.DataFrame(rows, columns=HNSCC_TG4050_EPITOPE_HLA_AUDIT_COLUMNS)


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


def build_rcc_vaccine_viral_beta_neighbors(
    expanded_tcrs: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    max_cdr3b_edit_distance: int = 1,
    neighbors_per_tcr: int = 25,
) -> pd.DataFrame:
    """Find exact and one-edit public viral beta-chain neighbors for RCC vaccine TCRs."""
    if max_cdr3b_edit_distance < 0:
        raise ValueError("max_cdr3b_edit_distance must be nonnegative.")
    if neighbors_per_tcr <= 0:
        raise ValueError("neighbors_per_tcr must be positive.")

    rcc = _prepare_rcc_vaccine_tcrs(expanded_tcrs)
    viral = _prepare_viral_tcrs_for_beta_screen(viral_tcrs)
    if rcc.empty or viral.empty:
        return pd.DataFrame(columns=RCC_VACCINE_VIRAL_BETA_NEIGHBOR_COLUMNS)

    lookup = _build_cdr3b_delete_lookup(viral, max_cdr3b_edit_distance)

    rows = []
    for rcc_row in rcc.to_dict("records"):
        neighbors = _nearest_viral_cdr3b_neighbors(
            rcc_row["rcc_cdr3b"],
            lookup,
            max_cdr3b_edit_distance,
        )
        neighbor_rows = sorted(
            (
                _rcc_vaccine_viral_neighbor_row(rcc_row, viral_row, neighbor_rank=0)
                for viral_row in neighbors
            ),
            key=_rcc_vaccine_viral_neighbor_sort_key,
        )[:neighbors_per_tcr]
        for neighbor_rank, row in enumerate(neighbor_rows, start=1):
            rows.append(
                {
                    **row,
                    "neighbor_rank": neighbor_rank,
                }
            )

    if not rows:
        return pd.DataFrame(columns=RCC_VACCINE_VIRAL_BETA_NEIGHBOR_COLUMNS)

    return pd.DataFrame(rows, columns=RCC_VACCINE_VIRAL_BETA_NEIGHBOR_COLUMNS)


def build_rcc_vaccine_viral_beta_chain_summary(
    expanded_tcrs: pd.DataFrame,
    viral_neighbors: pd.DataFrame,
) -> pd.DataFrame:
    """Collapse RCC vaccine viral beta-neighbor rows to one row per beta chain."""
    tcrs = build_rcc_vaccine_expanded_tcrs(
        expanded_tcrs.rename(
            columns={
                "patient_id": "Patient ID",
                "phenotype": "Phenotype",
            }
        ).assign(
            ClonotypeID=lambda df: (
                df.get("trbv", pd.Series("", index=df.index)).fillna("").astype(str)
                + ","
                + df.get("trbj", pd.Series("", index=df.index)).fillna("").astype(str)
                + ","
                + df.get("cdr3b", pd.Series("", index=df.index)).fillna("").astype(str)
            )
        )
    )
    if tcrs.empty:
        return pd.DataFrame(columns=RCC_VACCINE_VIRAL_BETA_CHAIN_SUMMARY_COLUMNS)

    summary = tcrs.copy()
    summary["viral_neighbor_count"] = 0
    summary["exact_cdr3b_neighbor_count"] = 0
    summary["one_edit_neighbor_count"] = 0
    summary["min_cdr3b_edit_distance"] = pd.NA
    summary["best_cdr3b_edit_similarity"] = 0.0
    summary["viral_species_count"] = 0
    summary["viral_species"] = ""

    if not viral_neighbors.empty:
        neighbors = viral_neighbors.copy()
        for column in (
            "study_id",
            "patient_id",
            "phenotype",
            "rcc_cdr3b",
            "rcc_trbv",
            "rcc_trbj",
            "viral_antigen_species",
        ):
            if column not in neighbors:
                neighbors[column] = ""
            neighbors[column] = neighbors[column].fillna("").astype(str).str.strip()
        for column in ("cdr3b_match",):
            if column not in neighbors:
                neighbors[column] = False
            neighbors[column] = neighbors[column].map(_truthy)
        for column in ("cdr3b_edit_distance", "cdr3b_edit_similarity"):
            if column not in neighbors:
                neighbors[column] = pd.NA
            neighbors[column] = pd.to_numeric(neighbors[column], errors="coerce")

        grouped = neighbors.groupby(
            ["study_id", "patient_id", "phenotype", "rcc_cdr3b", "rcc_trbv", "rcc_trbj"],
            sort=False,
        )
        stats = grouped.apply(_rcc_neighbor_summary, include_groups=False).reset_index()
        summary = summary.merge(
            stats.rename(
                columns={
                    "rcc_cdr3b": "cdr3b",
                    "rcc_trbv": "trbv",
                    "rcc_trbj": "trbj",
                }
            ),
            on=["study_id", "patient_id", "phenotype", "cdr3b", "trbv", "trbj"],
            how="left",
            suffixes=("", "_observed"),
        )
        for column in (
            "viral_neighbor_count",
            "exact_cdr3b_neighbor_count",
            "one_edit_neighbor_count",
            "best_cdr3b_edit_similarity",
            "viral_species_count",
        ):
            summary[column] = summary[f"{column}_observed"].fillna(summary[column])
            summary = summary.drop(columns=f"{column}_observed")
        for column in ("min_cdr3b_edit_distance", "viral_species"):
            summary[column] = summary[f"{column}_observed"].fillna(summary[column])
            summary = summary.drop(columns=f"{column}_observed")

    summary["viral_beta_status"] = summary["min_cdr3b_edit_distance"].map(
        _rcc_viral_beta_status
    )
    for column in (
        "viral_neighbor_count",
        "exact_cdr3b_neighbor_count",
        "one_edit_neighbor_count",
        "viral_species_count",
    ):
        summary[column] = pd.to_numeric(summary[column], errors="coerce").fillna(
            0
        ).astype(int)
    summary["min_cdr3b_edit_distance"] = pd.to_numeric(
        summary["min_cdr3b_edit_distance"],
        errors="coerce",
    ).astype("Int64")
    summary["best_cdr3b_edit_similarity"] = pd.to_numeric(
        summary["best_cdr3b_edit_similarity"],
        errors="coerce",
    ).fillna(0)
    return summary.loc[:, RCC_VACCINE_VIRAL_BETA_CHAIN_SUMMARY_COLUMNS]


def build_rcc_vaccine_viral_beta_matched_null(
    expanded_tcrs: pd.DataFrame,
    background_tcrs: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    permutation_count: int = 1000,
    random_state: int = 13,
    max_cdr3b_edit_distance: int = 1,
) -> pd.DataFrame:
    """Sample real beta chains matched to RCC CDR3-beta length and TRBJ usage."""
    if permutation_count <= 0:
        raise ValueError("permutation_count must be positive.")
    if max_cdr3b_edit_distance < 0:
        raise ValueError("max_cdr3b_edit_distance must be nonnegative.")

    target = _prepare_rcc_vaccine_tcrs(expanded_tcrs)
    background = _prepare_beta_background_tcrs(background_tcrs)
    viral = _prepare_viral_tcrs_for_beta_screen(viral_tcrs)
    if target.empty or background.empty or viral.empty:
        return pd.DataFrame(columns=RCC_VACCINE_VIRAL_BETA_MATCHED_NULL_COLUMNS)

    background = background.assign(cdr3b_length=lambda df: df["cdr3b"].str.len())
    same_trbj_length = {
        (trbj, int(cdr3b_length)): np.asarray(index, dtype=int)
        for (trbj, cdr3b_length), index in background.groupby(
            ["trbj", "cdr3b_length"],
            sort=True,
        ).indices.items()
    }
    same_length = {
        int(cdr3b_length): np.asarray(index, dtype=int)
        for cdr3b_length, index in background.groupby("cdr3b_length", sort=True).indices.items()
    }
    global_indices = background.index.to_numpy(dtype=int)

    lookup = _build_cdr3b_delete_lookup(viral, max_cdr3b_edit_distance)
    distance_cache: dict[str, int | None] = {}
    target_cdr3bs = target["rcc_cdr3b"].tolist()
    exact_total, one_edit_total = _viral_beta_status_totals(
        target_cdr3bs,
        lookup,
        max_cdr3b_edit_distance,
        distance_cache,
    )
    rows = [
        _rcc_viral_beta_matched_null_row(
            comparison="observed",
            permutation=0,
            chain_total=len(target_cdr3bs),
            exact_total=exact_total,
            one_edit_total=one_edit_total,
            same_trbj_length_sampled_total=0,
            same_length_sampled_total=0,
            global_sampled_total=0,
        )
    ]

    target_match_keys = list(zip(target["rcc_trbj"], target["rcc_cdr3b"].str.len()))
    rng = np.random.default_rng(random_state)
    for permutation in range(1, permutation_count + 1):
        sampled_cdr3bs = []
        tier_counts = {
            "same_trbj_length": 0,
            "same_length": 0,
            "global": 0,
        }
        for trbj, cdr3b_length in target_match_keys:
            indices = same_trbj_length.get((trbj, cdr3b_length))
            if indices is not None:
                tier = "same_trbj_length"
            else:
                indices = same_length.get(cdr3b_length, global_indices)
                tier = "same_length" if cdr3b_length in same_length else "global"

            sampled_index = int(rng.choice(indices))
            sampled_cdr3bs.append(background.at[sampled_index, "cdr3b"])
            tier_counts[tier] += 1

        exact_total, one_edit_total = _viral_beta_status_totals(
            sampled_cdr3bs,
            lookup,
            max_cdr3b_edit_distance,
            distance_cache,
        )
        rows.append(
            _rcc_viral_beta_matched_null_row(
                comparison="matched_null",
                permutation=permutation,
                chain_total=len(sampled_cdr3bs),
                exact_total=exact_total,
                one_edit_total=one_edit_total,
                same_trbj_length_sampled_total=tier_counts["same_trbj_length"],
                same_length_sampled_total=tier_counts["same_length"],
                global_sampled_total=tier_counts["global"],
            )
        )

    return pd.DataFrame(rows, columns=RCC_VACCINE_VIRAL_BETA_MATCHED_NULL_COLUMNS)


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


def _pdac_tcr_sample_sort_value(values: pd.Series) -> pd.Series:
    if values.name == "timepoint":
        return values.map(_pdac_timepoint_sort_key)

    return values


def _normalize_pdac_vaccine_contigs(
    contigs: pd.DataFrame,
    sample: dict[str, object],
) -> pd.DataFrame:
    normalized = normalize_10x_vdj_contigs(
        contigs=contigs,
        clonotypes=_pdac_clonotype_table_from_contigs(contigs),
        sample={
            "sample_accession": sample.get("sample_accession", ""),
            "gex_sample_accession": "",
            "patient_id": sample.get("patient_id", ""),
            "ls_status": "",
            "sort_type": sample.get("timepoint", ""),
            "epitope_id": sample.get("phase", ""),
        },
    )
    if normalized.empty:
        return pd.DataFrame(columns=PDAC_VACCINE_PAIRED_TCR_COLUMNS)

    return (
        normalized.rename(columns={"sort_type": "timepoint", "epitope_id": "phase"})
        .loc[:, PDAC_VACCINE_PAIRED_TCR_COLUMNS]
        .sort_values(["sample_accession", "barcode"], ignore_index=True)
    )


def _pdac_clonotype_table_from_contigs(contigs: pd.DataFrame) -> pd.DataFrame:
    if contigs.empty or "raw_clonotype_id" not in contigs or "barcode" not in contigs:
        return pd.DataFrame(columns=("clonotype_id", "frequency", "proportion"))

    clonotypes = contigs.copy()
    clonotypes["raw_clonotype_id"] = (
        clonotypes["raw_clonotype_id"].fillna("").astype(str).str.strip()
    )
    counts = (
        clonotypes.loc[clonotypes["raw_clonotype_id"].ne("")]
        .drop_duplicates(["raw_clonotype_id", "barcode"])
        .groupby("raw_clonotype_id")
        .size()
    )
    total = counts.sum()
    if total == 0:
        return pd.DataFrame(columns=("clonotype_id", "frequency", "proportion"))

    return pd.DataFrame(
        {
            "clonotype_id": counts.index,
            "frequency": counts.to_numpy(dtype=int),
            "proportion": counts.to_numpy(dtype=float) / total,
        }
    )


def _pdac_vaccine_alpha_beta_clones(paired_tcrs: pd.DataFrame) -> pd.DataFrame:
    columns = (
        "patient_id",
        "sample_accession",
        "timepoint",
        "phase",
        "cdr3a",
        "trav",
        "traj",
        "cdr3b",
        "trbv",
        "trbj",
    )
    if paired_tcrs.empty:
        return pd.DataFrame(columns=(*columns, "paired_cell_count"))

    tcrs = paired_tcrs.copy()
    for column in ("cdr3a", "cdr3b"):
        if column not in tcrs:
            tcrs[column] = ""
        tcrs[column] = tcrs[column].map(_clean_cdr3)
    for column in ("trav", "traj", "trbv", "trbj"):
        if column not in tcrs:
            tcrs[column] = ""
        tcrs[column] = tcrs[column].map(_clean_tcr_gene)
    for column in ("patient_id", "sample_accession", "timepoint", "phase"):
        if column not in tcrs:
            tcrs[column] = ""
        tcrs[column] = tcrs[column].fillna("").astype(str).str.strip()

    complete = tcrs.loc[tcrs[list(columns)].ne("").all(axis=1), list(columns)]
    if complete.empty:
        return pd.DataFrame(columns=(*columns, "paired_cell_count"))

    return (
        complete.groupby(list(columns), sort=False)
        .size()
        .rename("paired_cell_count")
        .reset_index()
    )


def _prepare_hnscc_tg4050_tcrs(paired_tcrs: pd.DataFrame) -> pd.DataFrame:
    columns = (
        "patient_id",
        "top_feature_name",
        "antigen_code",
        "feature_class",
        "cdr3a",
        "trav",
        "traj",
        "cdr3b",
        "trbv",
        "trbj",
    )
    output_columns = (
        "patient_id",
        "top_feature_name",
        "antigen_code",
        "feature_class",
        "tg4050_cdr3a",
        "tg4050_trav",
        "tg4050_traj",
        "tg4050_cdr3b",
        "tg4050_trbv",
        "tg4050_trbj",
        "paired_cell_count",
    )
    if paired_tcrs.empty:
        return pd.DataFrame(columns=output_columns)

    tcrs = paired_tcrs.copy()
    for column in ("cdr3a", "cdr3b"):
        if column not in tcrs:
            tcrs[column] = ""
        tcrs[column] = tcrs[column].map(_clean_cdr3)
    for column in ("trav", "traj", "trbv", "trbj"):
        if column not in tcrs:
            tcrs[column] = ""
        tcrs[column] = tcrs[column].map(_clean_tcr_gene)
    for column in ("patient_id", "top_feature_name", "antigen_code", "feature_class"):
        if column not in tcrs:
            tcrs[column] = ""
        tcrs[column] = tcrs[column].fillna("").astype(str).str.strip()

    complete = tcrs.loc[tcrs[list(columns)].ne("").all(axis=1), list(columns)]
    if complete.empty:
        return pd.DataFrame(columns=output_columns)

    return (
        complete.groupby(list(columns), sort=False)
        .size()
        .rename("paired_cell_count")
        .reset_index()
        .rename(
            columns={
                "cdr3a": "tg4050_cdr3a",
                "trav": "tg4050_trav",
                "traj": "tg4050_traj",
                "cdr3b": "tg4050_cdr3b",
                "trbv": "tg4050_trbv",
                "trbj": "tg4050_trbj",
            }
        )
        .loc[:, output_columns]
        .reset_index(drop=True)
    )


def _read_hnscc_tg4050_top_features(
    raw_dir: Path,
    gex_sample_accession: str,
) -> pd.DataFrame:
    features = pd.read_csv(
        _required_raw_path(raw_dir, f"{gex_sample_accession}_TG4050_features.tsv.gz"),
        sep="\t",
        header=None,
        names=["feature_id", "feature_name", "feature_type"],
    )
    features["feature_index"] = range(1, len(features) + 1)
    features = features.loc[
        features["feature_type"].eq("Antibody Capture"),
        ["feature_index", "feature_name"],
    ].copy()

    barcodes = pd.read_csv(
        _required_raw_path(raw_dir, f"{gex_sample_accession}_TG4050_barcodes.tsv.gz"),
        sep="\t",
        header=None,
        names=["barcode"],
    )
    barcodes["barcode_index"] = range(1, len(barcodes) + 1)

    counts = _read_hnscc_tg4050_feature_matrix(
        _required_raw_path(raw_dir, f"{gex_sample_accession}_TG4050_matrix.mtx.gz"),
        antibody_feature_indices=set(features["feature_index"]),
    )
    if counts.empty:
        return pd.DataFrame(
            columns=(
                "barcode",
                "top_feature_name",
                "top_feature_count",
                "top_feature_fraction",
                "patient_id",
                "antigen_code",
                "feature_class",
            )
        )

    counts = counts.merge(features, on="feature_index", how="inner").merge(
        barcodes,
        on="barcode_index",
        how="inner",
    )
    totals = (
        counts.groupby("barcode", sort=False)["feature_count"]
        .sum()
        .rename("feature_total")
    )
    top = (
        counts.sort_values(
            ["barcode", "feature_count", "feature_name"],
            ascending=[True, False, True],
        )
        .drop_duplicates("barcode", keep="first")
        .merge(totals, on="barcode", how="left")
    )
    parsed = top["feature_name"].map(_parse_hnscc_tg4050_feature)
    top["patient_id"] = [value[0] for value in parsed]
    top["antigen_code"] = [value[1] for value in parsed]
    top["feature_class"] = [
        "viral_control"
        if antigen_code in _HNSCC_TG4050_VIRAL_FEATURES
        else "vaccine_neoantigen"
        for antigen_code in top["antigen_code"]
    ]
    top["top_feature_fraction"] = (
        top["feature_count"] / top["feature_total"]
    ).fillna(0.0)
    top = top.rename(
        columns={
            "feature_name": "top_feature_name",
            "feature_count": "top_feature_count",
        }
    )
    return top.loc[
        :,
        [
            "barcode",
            "top_feature_name",
            "top_feature_count",
            "top_feature_fraction",
            "patient_id",
            "antigen_code",
            "feature_class",
        ],
    ]


def _read_hnscc_tg4050_feature_matrix(
    matrix_path: Path,
    antibody_feature_indices: set[int],
) -> pd.DataFrame:
    chunks = []
    reader = pd.read_csv(
        matrix_path,
        sep=" ",
        header=None,
        names=["feature_index", "barcode_index", "feature_count"],
        skiprows=3,
        compression="gzip",
        chunksize=1_000_000,
    )
    for chunk in reader:
        chunk = chunk.loc[chunk["feature_index"].isin(antibody_feature_indices)]
        if not chunk.empty:
            chunks.append(chunk)

    if not chunks:
        return pd.DataFrame(
            columns=["feature_index", "barcode_index", "feature_count"]
        )

    return pd.concat(chunks, ignore_index=True)


def _parse_hnscc_tg4050_feature(feature_name: object) -> tuple[str, str]:
    parts = str(feature_name).strip().split("-")
    if len(parts) < 2:
        return "", ""

    return f"TG4050-{parts[0]}", "-".join(parts[1:])


def _parse_hnscc_tg4050_fig4g_tetramers(fig4g: pd.DataFrame) -> pd.DataFrame:
    columns = (
        "nature_patient_id",
        "nature_tetramer",
        "feature_class",
        "hla",
        "fig4g_cell_count",
        "fig4g_clonotype_count",
    )
    if fig4g.empty or "Neoantigen" not in fig4g:
        return pd.DataFrame(columns=columns)

    rows = []
    for row in fig4g.to_dict("records"):
        match = _HNSCC_TG4050_FIG4G_TETRAMER.match(
            str(row.get("Neoantigen", "")).strip()
        )
        if match is None:
            continue

        tetramer = match.group("tetramer")
        rows.append(
            {
                "nature_patient_id": match.group("patient"),
                "nature_tetramer": tetramer,
                "feature_class": _hnscc_tg4050_feature_class(tetramer),
                "hla": _hnscc_tg4050_hla_from_compact(match.group("hla")),
                "n_cells": _hnscc_tg4050_int(row.get("n_cells", 0)),
                "clonotype": str(row.get("clonotype", "")).strip(),
            }
        )

    if not rows:
        return pd.DataFrame(columns=columns)

    parsed = pd.DataFrame(rows)
    grouped = (
        parsed.groupby(
            ["nature_patient_id", "nature_tetramer", "feature_class"],
            sort=False,
            as_index=False,
        )
        .agg(
            hla=("hla", "first"),
            fig4g_cell_count=("n_cells", "sum"),
            fig4g_clonotype_count=("clonotype", "nunique"),
        )
        .astype(
            {
                "fig4g_cell_count": int,
                "fig4g_clonotype_count": int,
            }
        )
    )
    return grouped.loc[:, columns]


def _parse_hnscc_tg4050_supplement_tetramers(
    clonotypes: pd.DataFrame,
) -> pd.DataFrame:
    columns = (
        "nature_patient_id",
        "nature_tetramer",
        "feature_class",
        "supplement_cell_count",
        "supplement_clonotype_count",
    )
    if clonotypes.empty or "Tetramer" not in clonotypes:
        return pd.DataFrame(columns=columns)

    rows = []
    for row in clonotypes.to_dict("records"):
        match = _HNSCC_TG4050_SUPP_TETRAMER.match(
            str(row.get("Tetramer", "")).strip()
        )
        if match is None:
            continue

        tetramer = match.group("tetramer")
        if tetramer == "Flu":
            tetramer = "FLU"
        rows.append(
            {
                "nature_patient_id": match.group("patient"),
                "nature_tetramer": tetramer,
                "feature_class": _hnscc_tg4050_feature_class(tetramer),
                "n_cells": _hnscc_tg4050_int(row.get("n_cells", 0)),
            }
        )

    if not rows:
        return pd.DataFrame(columns=columns)

    parsed = pd.DataFrame(rows)
    grouped = (
        parsed.groupby(
            ["nature_patient_id", "nature_tetramer", "feature_class"],
            sort=False,
            as_index=False,
        )
        .agg(
            supplement_cell_count=("n_cells", "sum"),
            supplement_clonotype_count=("n_cells", "size"),
        )
        .astype(
            {
                "supplement_cell_count": int,
                "supplement_clonotype_count": int,
            }
        )
    )
    return grouped.loc[:, columns]


def _hnscc_tg4050_epitope_hla_audit_row(
    row: dict[str, object],
    compact_reference: set[str],
) -> dict[str, object]:
    antigen_code = str(row.get("antigen_code", "")).strip()
    feature_class = str(row.get("feature_class", "")).strip()
    top_feature_name = str(row.get("top_feature_name", "")).strip()

    length_match = _HNSCC_TG4050_ANTIGEN_CODE_LENGTH.search(antigen_code)
    is_viral = feature_class == "viral_control"
    return {
        "patient_id": str(row.get("patient_id", "")).strip(),
        "top_feature_name": top_feature_name,
        "antigen_code": antigen_code,
        "feature_class": feature_class,
        "peptide_length": int(length_match.group("length")) if length_match else 0,
        "paired_cell_count": _hnscc_tg4050_int(row.get("paired_cell_count", 0)),
        "paired_alpha_beta_count": _hnscc_tg4050_int(
            row.get("paired_alpha_beta_count", 0)
        ),
        "geo_citeseq_feature_public": bool(top_feature_name),
        "geo_series_barcode_public": (
            _compact_hnscc_tg4050_feature_name(top_feature_name) in compact_reference
        ),
        "exact_peptide_public": False,
        "exact_hla_public": False,
        "model_ready": False,
        "mapping_status": (
            "viral_control_context_only" if is_viral else "missing_exact_peptide_hla"
        ),
        "evidence": (
            "Viral-control tag; retained for specificity controls rather than "
            "patient-specific neoantigen modeling."
            if is_viral
            else "GEO exposes this deidentified tetramer tag, but the public "
            "Nature files expose only a separate HN/Neo/HLA tetramer namespace "
            "and no exact minimal peptide crosswalk."
        ),
    }


def _hnscc_tg4050_feature_class(tetramer: object) -> str:
    return (
        "vaccine_neoantigen"
        if str(tetramer).strip().startswith("Neo")
        else "viral_control"
    )


def _hnscc_tg4050_hla_from_compact(value: object) -> str:
    value = str(value).strip()
    if not re.fullmatch(r"[AB]\d{4}", value):
        return ""

    return f"HLA-{value[0]}*{value[1:3]}:{value[3:5]}"


def _compact_hnscc_tg4050_feature_name(value: object) -> str:
    return str(value).strip().replace("-", "")


def _hnscc_tg4050_int(value: object) -> int:
    number = pd.to_numeric(value, errors="coerce")
    if pd.isna(number):
        return 0

    return int(number)


def _prepare_rcc_vaccine_tcrs(expanded_tcrs: pd.DataFrame) -> pd.DataFrame:
    tcrs = expanded_tcrs.copy()
    for column in RCC_VACCINE_TCR_COLUMNS:
        if column not in tcrs:
            tcrs[column] = ""

    tcrs = tcrs.rename(
        columns={
            "cdr3b": "rcc_cdr3b",
            "trbv": "rcc_trbv",
            "trbj": "rcc_trbj",
        }
    )
    tcrs["rcc_cdr3b"] = tcrs["rcc_cdr3b"].map(_clean_cdr3)
    tcrs["rcc_trbv"] = tcrs["rcc_trbv"].map(_clean_tcr_gene)
    tcrs["rcc_trbj"] = tcrs["rcc_trbj"].map(_clean_tcr_gene)
    for column in ("study_id", "patient_id", "phenotype"):
        tcrs[column] = tcrs[column].fillna("").astype(str).str.strip()

    return (
        tcrs.loc[tcrs["rcc_cdr3b"].ne("")]
        .loc[
            :,
            (
                "study_id",
                "patient_id",
                "phenotype",
                "rcc_cdr3b",
                "rcc_trbv",
                "rcc_trbj",
            ),
        ]
        .drop_duplicates()
        .reset_index(drop=True)
    )


def _prepare_viral_tcrs_for_beta_screen(viral_tcrs: pd.DataFrame) -> pd.DataFrame:
    columns = (
        "source_db",
        "source_record",
        "complex_id",
        "epitope",
        "antigen_species",
        "hla",
        "mhc_a",
        "mhc_b",
        "cdr3a",
        "trav",
        "traj",
        "cdr3b",
        "trbv",
        "trbj",
        "vdjdb_score",
        "reference",
    )
    viral = viral_tcrs.copy()
    for column in columns:
        if column not in viral:
            viral[column] = ""

    viral = viral.rename(columns={column: f"viral_{column}" for column in columns})
    viral["viral_cdr3b"] = viral["viral_cdr3b"].map(_clean_cdr3)
    for column in ("viral_trbv", "viral_trbj", "viral_trav", "viral_traj"):
        viral[column] = viral[column].map(_clean_tcr_gene)
    for column in viral.columns.difference(
        ("viral_cdr3b", "viral_trbv", "viral_trbj", "viral_trav", "viral_traj")
    ):
        viral[column] = viral[column].fillna("").astype(str).str.strip()

    return viral.loc[
        viral["viral_cdr3b"].ne(""),
        [f"viral_{column}" for column in columns],
    ].reset_index(drop=True)


def _prepare_beta_background_tcrs(background_tcrs: pd.DataFrame) -> pd.DataFrame:
    background = background_tcrs.copy()
    for column in ("cdr3b", "trbv", "trbj"):
        if column not in background:
            background[column] = ""

    background["cdr3b"] = background["cdr3b"].map(_clean_cdr3)
    background["trbv"] = background["trbv"].map(_clean_tcr_gene)
    background["trbj"] = background["trbj"].map(_clean_tcr_gene)
    return (
        background.loc[background["cdr3b"].ne(""), ["cdr3b", "trbv", "trbj"]]
        .drop_duplicates()
        .reset_index(drop=True)
    )


def _rcc_vaccine_viral_neighbor_row(
    rcc_row: dict[str, object],
    viral_row: dict[str, object],
    neighbor_rank: int,
) -> dict[str, object]:
    trbv_match = _shared_match(rcc_row["rcc_trbv"], viral_row["viral_trbv"])
    trbj_match = _shared_match(rcc_row["rcc_trbj"], viral_row["viral_trbj"])
    return {
        "neighbor_id": _rcc_neighbor_id(
            rcc_row["patient_id"],
            rcc_row["rcc_cdr3b"],
            viral_row["viral_source_record"],
        ),
        "neighbor_rank": neighbor_rank,
        **rcc_row,
        **viral_row,
        "cdr3b_match": int(viral_row["cdr3b_edit_distance"]) == 0,
        "trbv_match": trbv_match,
        "trbj_match": trbj_match,
    }


def _hnscc_tg4050_viral_neighbor_row(
    tcr_row: dict[str, object],
    viral_row: dict[str, object],
    neighbor_rank: int,
) -> dict[str, object]:
    trbv_match = _shared_match(tcr_row["tg4050_trbv"], viral_row["viral_trbv"])
    trbj_match = _shared_match(tcr_row["tg4050_trbj"], viral_row["viral_trbj"])
    return {
        "neighbor_id": _hnscc_tg4050_neighbor_id(
            tcr_row["patient_id"],
            tcr_row["top_feature_name"],
            tcr_row["tg4050_cdr3a"],
            tcr_row["tg4050_trav"],
            tcr_row["tg4050_traj"],
            tcr_row["tg4050_cdr3b"],
            tcr_row["tg4050_trbv"],
            tcr_row["tg4050_trbj"],
            viral_row["viral_source_record"],
        ),
        "neighbor_rank": neighbor_rank,
        **tcr_row,
        **viral_row,
        "cdr3b_match": int(viral_row["cdr3b_edit_distance"]) == 0,
        "trbv_match": trbv_match,
        "trbj_match": trbj_match,
    }


def _build_cdr3b_delete_lookup(
    viral: pd.DataFrame,
    max_cdr3b_edit_distance: int,
) -> _ViralCdr3bDeleteLookup:
    rows_by_sequence = {
        sequence: group.copy()
        for sequence, group in viral.groupby("viral_cdr3b", dropna=False)
    }
    sequences_by_delete: dict[str, set[str]] = defaultdict(set)
    for sequence in rows_by_sequence:
        for deleted in _deletion_variants(sequence, max_cdr3b_edit_distance):
            sequences_by_delete[deleted].add(sequence)

    return _ViralCdr3bDeleteLookup(
        rows_by_sequence=rows_by_sequence,
        sequences_by_delete=dict(sequences_by_delete),
    )


def _nearest_viral_cdr3b_neighbors(
    rcc_cdr3b: str,
    lookup: _ViralCdr3bDeleteLookup,
    max_cdr3b_edit_distance: int,
) -> list[dict[str, object]]:
    candidate_sequences: set[str] = set()
    for deleted in _deletion_variants(rcc_cdr3b, max_cdr3b_edit_distance):
        candidate_sequences.update(lookup.sequences_by_delete.get(deleted, set()))

    rows = []
    for sequence in candidate_sequences:
        length_delta = len(sequence) - len(rcc_cdr3b)
        if abs(length_delta) > max_cdr3b_edit_distance:
            continue

        distance = edit_distance(rcc_cdr3b, sequence)
        if distance > max_cdr3b_edit_distance:
            continue

        edit_similarity_score = 1 - distance / max(len(rcc_cdr3b), len(sequence))
        for row in lookup.rows_by_sequence[sequence].to_dict("records"):
            rows.append(
                {
                    **row,
                    "cdr3b_length_delta": length_delta,
                    "cdr3b_edit_distance": distance,
                    "cdr3b_edit_similarity": edit_similarity_score,
                }
            )

    return sorted(
        rows,
        key=lambda row: (
            int(row["cdr3b_edit_distance"]),
            abs(int(row["cdr3b_length_delta"])),
            -_sort_score(row["viral_vdjdb_score"]),
            row["viral_antigen_species"],
            row["viral_epitope"],
            row["viral_source_record"],
        ),
    )


def _nearest_viral_cdr3b_distance(
    cdr3b: str,
    lookup: _ViralCdr3bDeleteLookup,
    max_cdr3b_edit_distance: int,
) -> int | None:
    min_distance: int | None = None
    candidate_sequences: set[str] = set()
    for deleted in _deletion_variants(cdr3b, max_cdr3b_edit_distance):
        candidate_sequences.update(lookup.sequences_by_delete.get(deleted, set()))

    for sequence in candidate_sequences:
        if abs(len(sequence) - len(cdr3b)) > max_cdr3b_edit_distance:
            continue

        distance = edit_distance(cdr3b, sequence)
        if distance > max_cdr3b_edit_distance:
            continue
        if min_distance is None or distance < min_distance:
            min_distance = distance
            if min_distance == 0:
                return min_distance

    return min_distance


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


def _clean_cdr3(value: object) -> str:
    text = str(value).strip()
    return normalize_cdr3(text) if text and text.lower() != "nan" else ""


def _clean_tcr_gene(value: object) -> str:
    text = str(value).strip()
    if not text or text.lower() == "nan":
        return ""

    return normalize_tcr_gene(text).split("*", maxsplit=1)[0]


def _shared_match(left: object, right: object) -> bool:
    return bool(left and right and left == right)


def _rcc_vaccine_viral_neighbor_sort_key(row: dict[str, object]) -> tuple:
    return (
        int(row["cdr3b_edit_distance"]),
        not bool(row["trbv_match"]),
        not bool(row["trbj_match"]),
        abs(int(row["cdr3b_length_delta"])),
        -_sort_score(row["viral_vdjdb_score"]),
        row["viral_antigen_species"],
        row["viral_epitope"],
        row["viral_source_record"],
    )


def _sort_score(value: object) -> float:
    score = pd.to_numeric(value, errors="coerce")
    return -1.0 if pd.isna(score) else float(score)


def _rcc_neighbor_summary(group: pd.DataFrame) -> pd.Series:
    species = sorted(set(group["viral_antigen_species"]) - {""})
    distances = pd.to_numeric(group["cdr3b_edit_distance"], errors="coerce")
    similarities = pd.to_numeric(group["cdr3b_edit_similarity"], errors="coerce")
    return pd.Series(
        {
            "viral_neighbor_count": len(group),
            "exact_cdr3b_neighbor_count": int(distances.eq(0).sum()),
            "one_edit_neighbor_count": int(distances.eq(1).sum()),
            "min_cdr3b_edit_distance": int(distances.min()),
            "best_cdr3b_edit_similarity": float(similarities.max()),
            "viral_species_count": len(species),
            "viral_species": ";".join(species),
        }
    )


def _hnscc_tg4050_neighbor_summary(group: pd.DataFrame) -> pd.Series:
    species = sorted(set(group["viral_antigen_species"]) - {""})
    distances = pd.to_numeric(group["cdr3b_edit_distance"], errors="coerce")
    similarities = pd.to_numeric(group["cdr3b_edit_similarity"], errors="coerce")
    return pd.Series(
        {
            "min_cdr3b_edit_distance": int(distances.min()),
            "best_cdr3b_edit_similarity": float(similarities.max()),
            "viral_species_count": len(species),
            "viral_species": ";".join(species),
        }
    )


def _hnscc_tg4050_report_sort_key(values: pd.Series) -> pd.Series:
    if values.name == "feature_class":
        return values.map({"vaccine_neoantigen": 0, "viral_control": 1}).fillna(2)

    return values


def _hnscc_tg4050_exact_interpretation(row: dict[str, object]) -> str:
    exact_count = int(row["exact_cdr3b_alpha_beta_count"])
    if exact_count == 0:
        return "no exact public viral beta-chain reuse"
    if row["feature_class"] == "viral_control":
        return "viral-control tag with expected exact public viral beta-chain reuse"
    if exact_count == 1:
        return "vaccine tag with one exact public viral beta-chain reuse event"

    return "vaccine tag with multiple exact public viral beta-chain reuse events"


def _rcc_viral_beta_status(distance: object) -> str:
    if pd.isna(distance):
        return "none"

    return "exact" if int(distance) == 0 else "one_edit"


def _viral_beta_status_totals(
    cdr3bs: list[str],
    lookup: _ViralCdr3bDeleteLookup,
    max_cdr3b_edit_distance: int,
    distance_cache: dict[str, int | None],
) -> tuple[int, int]:
    exact_total = 0
    one_edit_total = 0
    for cdr3b in cdr3bs:
        distance = _nearest_cached_viral_cdr3b_distance(
            cdr3b,
            lookup,
            max_cdr3b_edit_distance,
            distance_cache,
        )
        if distance == 0:
            exact_total += 1
        elif distance is not None:
            one_edit_total += 1

    return exact_total, one_edit_total


def _nearest_cached_viral_cdr3b_distance(
    cdr3b: str,
    lookup: _ViralCdr3bDeleteLookup,
    max_cdr3b_edit_distance: int,
    distance_cache: dict[str, int | None],
) -> int | None:
    if cdr3b not in distance_cache:
        distance_cache[cdr3b] = _nearest_viral_cdr3b_distance(
            cdr3b,
            lookup,
            max_cdr3b_edit_distance,
        )

    return distance_cache[cdr3b]


def _pdac_vaccine_recall_viral_enrichment_row(
    patient_id: str,
    pre_vaccine_alpha_beta_count: int,
    clones: pd.DataFrame,
) -> dict[str, object]:
    preexisting = clones.loc[clones["preexisting"]]
    not_seen_pre = clones.loc[~clones["preexisting"]]

    preexisting_exact = _viral_status_count(preexisting, "exact")
    preexisting_one_edit = _viral_status_count(preexisting, "one_edit")
    preexisting_viral = preexisting_exact + preexisting_one_edit
    not_seen_pre_exact = _viral_status_count(not_seen_pre, "exact")
    not_seen_pre_one_edit = _viral_status_count(not_seen_pre, "one_edit")
    not_seen_pre_viral = not_seen_pre_exact + not_seen_pre_one_edit

    preexisting_total = len(preexisting)
    not_seen_pre_total = len(not_seen_pre)
    preexisting_none = preexisting_total - preexisting_viral
    not_seen_pre_none = not_seen_pre_total - not_seen_pre_viral

    fisher = fisher_exact(
        [
            [preexisting_viral, preexisting_none],
            [not_seen_pre_viral, not_seen_pre_none],
        ],
    )
    odds_ratio = (
        (preexisting_viral + 0.5)
        * (not_seen_pre_none + 0.5)
        / ((preexisting_none + 0.5) * (not_seen_pre_viral + 0.5))
    )

    return {
        "patient_id": patient_id,
        "pre_vaccine_alpha_beta_count": pre_vaccine_alpha_beta_count,
        "post_alpha_beta_count": len(clones),
        "preexisting_alpha_beta_count": preexisting_total,
        "not_seen_pre_alpha_beta_count": not_seen_pre_total,
        "preexisting_viral_beta_count": preexisting_viral,
        "preexisting_exact_count": preexisting_exact,
        "preexisting_one_edit_count": preexisting_one_edit,
        "not_seen_pre_viral_beta_count": not_seen_pre_viral,
        "not_seen_pre_exact_count": not_seen_pre_exact,
        "not_seen_pre_one_edit_count": not_seen_pre_one_edit,
        "preexisting_viral_beta_fraction": (
            preexisting_viral / preexisting_total
            if preexisting_total
            else float("nan")
        ),
        "not_seen_pre_viral_beta_fraction": (
            not_seen_pre_viral / not_seen_pre_total
            if not_seen_pre_total
            else float("nan")
        ),
        "log2_pseudocount_odds_ratio": math.log2(odds_ratio),
        "fisher_exact_odds_ratio": float(fisher.statistic),
        "fisher_exact_p_value": float(fisher.pvalue),
    }


def _viral_status_count(clones: pd.DataFrame, status: str) -> int:
    return int(clones["viral_beta_status"].eq(status).sum())


def _rcc_viral_beta_matched_null_row(
    comparison: str,
    permutation: int,
    chain_total: int,
    exact_total: int,
    one_edit_total: int,
    same_trbj_length_sampled_total: int,
    same_length_sampled_total: int,
    global_sampled_total: int,
) -> dict[str, object]:
    viral_neighbor_total = exact_total + one_edit_total
    return {
        "comparison": comparison,
        "permutation": permutation,
        "chain_total": chain_total,
        "exact_total": exact_total,
        "one_edit_total": one_edit_total,
        "viral_neighbor_total": viral_neighbor_total,
        "exact_fraction": exact_total / chain_total if chain_total else float("nan"),
        "viral_neighbor_fraction": (
            viral_neighbor_total / chain_total if chain_total else float("nan")
        ),
        "same_trbj_length_sampled_total": same_trbj_length_sampled_total,
        "same_length_sampled_total": same_length_sampled_total,
        "global_sampled_total": global_sampled_total,
    }


def _required_raw_path(raw_dir: Path, filename: object) -> Path:
    path = raw_dir / str(filename)
    if not path.exists():
        raise FileNotFoundError(f"Missing 10x VDJ file: {path}")

    return path


def _top_clonotype_cell_count(pairs: pd.DataFrame) -> int:
    if pairs.empty:
        return 0

    return int(pairs.groupby("raw_clonotype_id").size().max())


def _top_clonotype_cell_fraction(pairs: pd.DataFrame) -> float:
    if pairs.empty:
        return 0.0

    return _top_clonotype_cell_count(pairs) / len(pairs)


def _pdac_vaccine_preexisting_summary_row(
    patient_id: str,
    sample_accession: str,
    timepoint: str,
    post_paired_cell_count: int,
    post_alpha_beta_count: int,
    pre_vaccine_alpha_beta_count: int,
    recalled_cell_count: int,
    recalled_alpha_beta_count: int,
) -> dict[str, object]:
    return {
        "patient_id": patient_id,
        "sample_accession": sample_accession,
        "timepoint": timepoint,
        "post_paired_cell_count": post_paired_cell_count,
        "post_alpha_beta_count": post_alpha_beta_count,
        "pre_vaccine_alpha_beta_count": pre_vaccine_alpha_beta_count,
        "recalled_cell_count": recalled_cell_count,
        "recalled_alpha_beta_count": recalled_alpha_beta_count,
        "recalled_cell_fraction": (
            recalled_cell_count / post_paired_cell_count
            if post_paired_cell_count
            else float("nan")
        ),
        "recalled_alpha_beta_fraction": (
            recalled_alpha_beta_count / post_alpha_beta_count
            if post_alpha_beta_count
            else float("nan")
        ),
    }


def _truthy(value: object) -> bool:
    return str(value).strip().lower() in {"1", "true", "yes"}


def _rcc_neighbor_id(
    patient_id: object,
    cdr3b: object,
    viral_source_record: object,
) -> str:
    digest = hashlib.sha1(
        f"{patient_id}|{cdr3b}|{viral_source_record}".encode()
    ).hexdigest()[:12]
    return f"rcc_viral_beta:{digest}"


def _hnscc_tg4050_neighbor_id(
    patient_id: object,
    top_feature_name: object,
    cdr3a: object,
    trav: object,
    traj: object,
    cdr3b: object,
    trbv: object,
    trbj: object,
    viral_source_record: object,
) -> str:
    digest = hashlib.sha1(
        "|".join(
            str(value)
            for value in (
                patient_id,
                top_feature_name,
                cdr3a,
                trav,
                traj,
                cdr3b,
                trbv,
                trbj,
                viral_source_record,
            )
        ).encode()
    ).hexdigest()[:12]
    return f"hnscc_tg4050_viral_beta:{digest}"
