"""Duzagac single-cell TCR ingest helpers."""

from __future__ import annotations

import math
import re
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

from tcrmimicry.ls_supplements import normalize_epitope_id
from tcrmimicry.tcr import normalize_cdr3, normalize_tcr_gene

DUZAGAC_SCRNA_SERIES = "GSE313248"
DUZAGAC_SCTCR_SERIES = "GSE313246"
DUZAGAC_MIN_POWERED_CLONOTYPES = 20

DUZAGAC_SAMPLE_COLUMNS = (
    "sample_accession",
    "gex_sample_accession",
    "patient_id",
    "ls_status",
    "sort_type",
    "epitope_id",
    "sample_title",
    "clonotypes_file",
    "contigs_file",
)

DUZAGAC_PAIRED_TCR_COLUMNS = (
    "cell_id",
    "sample_accession",
    "gex_sample_accession",
    "patient_id",
    "ls_status",
    "sort_type",
    "epitope_id",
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

DUZAGAC_SAMPLE_SUMMARY_COLUMNS = (
    *DUZAGAC_SAMPLE_COLUMNS[:6],
    "paired_cell_count",
    "paired_clonotype_count",
    "paired_alpha_beta_count",
    "paired_beta_count",
    "top_clonotype_cell_count",
    "top_clonotype_cell_fraction",
)

DUZAGAC_BETA_GROUP_MATCH_COLUMNS = (
    "cell_id",
    "sample_accession",
    "gex_sample_accession",
    "patient_id",
    "ls_status",
    "sort_type",
    "sort_epitope_id",
    "sample_clonotype_id",
    "raw_clonotype_id",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "beta_group_id",
    "beta_group_epitope_id",
    "beta_group_hla",
    "same_sort_epitope",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "viral_neighbor_count",
    "exact_viral_cdr3b_reuse_count",
    "unique_viral_species",
    "best_viral_antigen_species",
    "best_viral_epitope",
)

DUZAGAC_BETA_GROUP_SAMPLE_SUMMARY_COLUMNS = (
    "sample_accession",
    "gex_sample_accession",
    "patient_id",
    "ls_status",
    "sort_type",
    "epitope_id",
    "paired_cell_count",
    "paired_clonotype_count",
    "recurrent_match_cells",
    "viral_neighbor_match_cells",
    "exact_viral_reuse_match_cells",
    "same_sort_epitope_viral_neighbor_cells",
    "recurrent_match_clonotypes",
    "viral_neighbor_match_clonotypes",
    "exact_viral_reuse_match_clonotypes",
    "recurrent_beta_groups",
    "viral_neighbor_beta_groups",
    "exact_viral_reuse_beta_groups",
    "recurrent_match_cell_fraction",
    "viral_neighbor_match_cell_fraction",
)

DUZAGAC_BETA_GROUP_STATUS_SUMMARY_COLUMNS = (
    "ls_status",
    "sort_type",
    "epitope_id",
    "sample_count",
    "paired_cell_count",
    "paired_clonotype_count",
    "viral_neighbor_positive_samples",
    "recurrent_match_cells",
    "viral_neighbor_match_cells",
    "exact_viral_reuse_match_cells",
    "recurrent_beta_groups",
    "viral_neighbor_beta_groups",
    "exact_viral_reuse_beta_groups",
    "viral_neighbor_match_cell_fraction",
)

DUZAGAC_ANTIGEN_PAN_T_COLUMNS = (
    "patient_id",
    "ls_status",
    "epitope_id",
    "antigen_sample_accession",
    "pan_t_sample_accession",
    "antigen_paired_cells",
    "pan_t_paired_cells",
    "antigen_paired_clonotypes",
    "pan_t_paired_clonotypes",
    "min_powered_clonotypes",
    "antigen_clonotype_powered",
    "pan_t_clonotype_powered",
    "clonotype_comparison_powered",
    "antigen_viral_neighbor_cells",
    "pan_t_viral_neighbor_cells",
    "antigen_exact_viral_reuse_cells",
    "pan_t_exact_viral_reuse_cells",
    "antigen_viral_neighbor_clonotypes",
    "pan_t_viral_neighbor_clonotypes",
    "antigen_exact_viral_reuse_clonotypes",
    "pan_t_exact_viral_reuse_clonotypes",
    "antigen_viral_neighbor_beta_groups",
    "pan_t_viral_neighbor_beta_groups",
    "antigen_viral_neighbor_cell_fraction",
    "pan_t_viral_neighbor_cell_fraction",
    "antigen_viral_neighbor_clonotype_fraction",
    "pan_t_viral_neighbor_clonotype_fraction",
    "viral_neighbor_cell_fraction_delta",
    "viral_neighbor_clonotype_fraction_delta",
    "viral_neighbor_cell_fraction_fold",
    "viral_neighbor_clonotype_fraction_fold",
    "viral_neighbor_cell_odds_ratio",
    "log2_viral_neighbor_cell_odds_ratio",
    "viral_neighbor_clonotype_odds_ratio",
    "log2_viral_neighbor_clonotype_odds_ratio",
)

DUZAGAC_ANTIGEN_PAN_T_STATUS_COLUMNS = (
    "ls_status",
    "patient_count",
    "powered_patient_count",
    "comparison_count",
    "powered_comparison_count",
    "powered_hit_comparison_count",
    "positive_powered_clonotype_comparisons",
    "positive_powered_cell_comparisons",
    "median_powered_log2_clonotype_odds_ratio",
    "median_powered_log2_cell_odds_ratio",
)

DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_COLUMNS = (
    "patient_id",
    "ls_status",
    "epitope_id",
    "antigen_sample_accession",
    "pan_t_sample_accession",
    "beta_group_id",
    "beta_group_hla",
    "cdr3b",
    "trbv",
    "trbj",
    "best_viral_antigen_species",
    "best_viral_epitope",
    "viral_neighbor_count",
    "exact_viral_cdr3b_reuse_count",
    "antigen_match_cells",
    "pan_t_match_cells",
    "antigen_match_clonotypes",
    "pan_t_match_clonotypes",
    "antigen_unique_alpha_beta_count",
    "pan_t_unique_alpha_beta_count",
    "antigen_dominant_alpha_beta_cells",
    "antigen_dominant_alpha_beta_fraction",
    "antigen_cell_fraction",
    "pan_t_cell_fraction",
    "viral_neighbor_cell_fraction_delta",
    "viral_neighbor_cell_fraction_fold",
    "viral_neighbor_cell_odds_ratio",
    "log2_viral_neighbor_cell_odds_ratio",
)

DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_COLUMNS = (
    *DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_COLUMNS,
    "state_joined_cells",
    "state_joined_fraction",
    "unique_cell_states",
    "cell_state_counts",
    "dominant_cell_state",
    "dominant_cell_state_cells",
    "dominant_cell_state_fraction",
)

DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_ENRICHMENT_COLUMNS = (
    *DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_COLUMNS,
    "driver_state_joined_cells",
    "background_state_joined_cells",
    "dominant_cell_state",
    "driver_dominant_state_cells",
    "background_dominant_state_cells",
    "driver_dominant_state_fraction",
    "background_dominant_state_fraction",
    "dominant_state_pseudocount_odds_ratio",
    "dominant_state_log2_pseudocount_odds_ratio",
    "dominant_state_fisher_exact_odds_ratio",
    "dominant_state_fisher_exact_p_value",
)

DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_COLUMNS = (
    "patient_id",
    "ls_status",
    "epitope_id",
    "antigen_sample_accession",
    "viral_like_beta_groups",
    "viral_like_antigen_cells",
    "state_joined_cells",
    "dominant_beta_group_id",
    "dominant_cdr3b",
    "dominant_best_viral_antigen_species",
    "dominant_cell_state",
    "dominant_beta_group_cells",
    "dominant_beta_group_cell_fraction",
    "dominant_beta_group_state_fraction",
    "unique_dominant_cell_states",
    "cell_state_counts",
    "beta_group_shannon_entropy",
    "beta_group_effective_count",
    "state_shannon_entropy",
    "state_effective_count",
    "signal_mode",
)

DUZAGAC_GEX_STATE_READINESS_COLUMNS = (
    "sample_accession",
    "gex_sample_accession",
    "patient_id",
    "ls_status",
    "sort_type",
    "epitope_id",
    "paired_cell_count",
    "gex_sample_in_geo",
    "gex_sample_supplementary_file_count",
    "seurat_object_filename",
    "seurat_object_url",
    "seurat_object_local_path",
    "seurat_object_cached",
    "ready_for_state_scoring",
    "next_action",
)

DUZAGAC_GEX_SAMPLE_BRIDGE_COLUMNS = (
    "sample_accession",
    "gex_sample_accession",
    "patient_id",
    "ls_status",
    "sort_type",
    "epitope_id",
    "gex_object_sample",
    "barcode_overlap",
    "candidate_gex_object_sample_count",
    "candidate_gex_object_samples",
    "mapped_to_gex",
)

DUZAGAC_TCR_STATE_COLUMNS = (
    *DUZAGAC_PAIRED_TCR_COLUMNS,
    "gex_object_sample",
    "seurat_cell_id",
    "seurat_cluster",
    "cell_state",
    "with_tcrseq",
    "state_joined",
)

DUZAGAC_TCR_STATE_SUMMARY_COLUMNS = (
    "sample_accession",
    "gex_sample_accession",
    "patient_id",
    "ls_status",
    "sort_type",
    "epitope_id",
    "cell_state",
    "state_joined_cell_count",
    "recurrent_match_cells",
    "viral_neighbor_match_cells",
    "exact_viral_reuse_match_cells",
    "state_cell_fraction",
    "state_viral_neighbor_cell_fraction",
)

DUZAGAC_TCR_STATE_ENRICHMENT_COLUMNS = (
    "cell_state",
    "viral_neighbor_cells",
    "other_recurrent_cells",
    "viral_neighbor_state_cells",
    "other_recurrent_state_cells",
    "viral_neighbor_nonstate_cells",
    "other_recurrent_nonstate_cells",
    "viral_neighbor_state_fraction",
    "other_recurrent_state_fraction",
    "pseudocount_odds_ratio",
    "log2_pseudocount_odds_ratio",
    "fisher_exact_odds_ratio",
    "fisher_exact_p_value",
)

DUZAGAC_TCR_CLONOTYPE_STATE_COLUMNS = (
    "sample_accession",
    "gex_sample_accession",
    "patient_id",
    "ls_status",
    "sort_type",
    "epitope_id",
    "sample_clonotype_id",
    "raw_clonotype_id",
    "paired_cell_count",
    "state_joined_cell_count",
    "recurrent_match_cells",
    "viral_neighbor_match_cells",
    "exact_viral_reuse_match_cells",
    "has_recurrent_match",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "cell_states",
    "dominant_cell_state",
    "dominant_cell_state_count",
    "dominant_cell_state_fraction",
)

DUZAGAC_TCR_CLONOTYPE_STATE_ENRICHMENT_COLUMNS = (
    "dominant_cell_state",
    "viral_neighbor_clonotypes",
    "other_recurrent_clonotypes",
    "viral_neighbor_state_clonotypes",
    "other_recurrent_state_clonotypes",
    "viral_neighbor_nonstate_clonotypes",
    "other_recurrent_nonstate_clonotypes",
    "viral_neighbor_state_fraction",
    "other_recurrent_state_fraction",
    "pseudocount_odds_ratio",
    "log2_pseudocount_odds_ratio",
    "fisher_exact_odds_ratio",
    "fisher_exact_p_value",
)

DUZAGAC_BETA_GROUP_COLUMNS = (
    "beta_group_id",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "viral_neighbor_count",
    "exact_viral_cdr3b_reuse_count",
    "unique_viral_species",
    "best_viral_antigen_species",
    "best_viral_epitope",
)

SEURAT_CELL_ID_RE = re.compile(r"^(?P<sample>SC\d+_\d+)_(?P<barcode>.+)$")
SAMPLE_TITLE_RE = re.compile(
    r"^(?:scTCR_)?Patient (?P<patient_id>[PS]\d+) (?P<sort_label>.+)$"
)
ANTIGEN_SUFFIX = " antigen-specific T cells"
PAN_T_LABEL = "pan-T cells"


def build_duzagac_single_cell_sample_manifest(
    geo_samples: pd.DataFrame,
    supplementary_files: pd.DataFrame,
) -> pd.DataFrame:
    """Build paired GEX/VDJ sample metadata for the Duzagac LS cohort."""
    if geo_samples.empty:
        return pd.DataFrame(columns=DUZAGAC_SAMPLE_COLUMNS)

    samples = geo_samples.loc[
        geo_samples["series_accession"].isin(
            {DUZAGAC_SCRNA_SERIES, DUZAGAC_SCTCR_SERIES}
        )
    ].copy()
    if samples.empty:
        return pd.DataFrame(columns=DUZAGAC_SAMPLE_COLUMNS)

    parsed = samples["title"].map(_parse_sample_title).apply(pd.Series)
    samples = pd.concat(
        [samples.reset_index(drop=True), parsed.reset_index(drop=True)],
        axis=1,
    )

    gex_lookup = _gex_sample_lookup(samples)
    file_lookup = _vdj_file_lookup(supplementary_files)
    vdj_samples = samples.loc[
        samples["series_accession"].eq(DUZAGAC_SCTCR_SERIES)
    ].copy()

    rows = []
    for row in vdj_samples.to_dict("records"):
        key = _sample_key(row)
        files = file_lookup.get(row["sample_accession"], {})
        rows.append(
            {
                "sample_accession": row["sample_accession"],
                "gex_sample_accession": gex_lookup.get(key, ""),
                "patient_id": row["patient_id"],
                "ls_status": row["ls_status"],
                "sort_type": row["sort_type"],
                "epitope_id": row["epitope_id"],
                "sample_title": row["title"],
                "clonotypes_file": files.get("clonotypes_file", ""),
                "contigs_file": files.get("contigs_file", ""),
            }
        )

    return pd.DataFrame(rows, columns=DUZAGAC_SAMPLE_COLUMNS).sort_values(
        ["sort_type", "patient_id", "epitope_id", "sample_accession"],
        ignore_index=True,
    )


def build_duzagac_paired_tcrs(
    raw_dir: Path,
    sample_manifest: pd.DataFrame,
) -> pd.DataFrame:
    """Normalize every Duzagac 10x VDJ sample into paired TRA/TRB cell rows."""
    pieces = []
    for sample in sample_manifest.to_dict("records"):
        contigs_path = _required_raw_path(raw_dir, sample["contigs_file"])
        clonotypes_path = _required_raw_path(raw_dir, sample["clonotypes_file"])

        pieces.append(
            normalize_10x_vdj_contigs(
                contigs=pd.read_csv(contigs_path),
                clonotypes=pd.read_csv(clonotypes_path),
                sample=sample,
            )
        )

    if not pieces:
        return pd.DataFrame(columns=DUZAGAC_PAIRED_TCR_COLUMNS)

    return pd.concat(pieces, ignore_index=True).loc[:, DUZAGAC_PAIRED_TCR_COLUMNS]


def normalize_10x_vdj_contigs(
    contigs: pd.DataFrame,
    clonotypes: pd.DataFrame,
    sample: pd.Series | dict[str, object],
) -> pd.DataFrame:
    """Collapse productive 10x TRA/TRB contigs to one paired TCR per barcode."""
    sample = dict(sample)
    if contigs.empty:
        return pd.DataFrame(columns=DUZAGAC_PAIRED_TCR_COLUMNS)

    filtered = contigs.copy()
    for column in ("umis", "reads", "length"):
        filtered[column] = pd.to_numeric(filtered.get(column), errors="coerce").fillna(0)

    keep = (
        filtered["chain"].isin(["TRA", "TRB"])
        & filtered.get("cdr3", pd.Series("", index=filtered.index)).map(_text).ne("")
        & filtered.get("is_cell", pd.Series(True, index=filtered.index)).map(_bool)
        & filtered.get("productive", pd.Series(True, index=filtered.index)).map(_bool)
        & filtered.get("full_length", pd.Series(True, index=filtered.index)).map(_bool)
        & filtered.get("high_confidence", pd.Series(True, index=filtered.index)).map(_bool)
    )
    filtered = filtered.loc[keep].copy()
    if filtered.empty:
        return pd.DataFrame(columns=DUZAGAC_PAIRED_TCR_COLUMNS)

    filtered = filtered.sort_values(
        ["barcode", "chain", "umis", "reads", "length", "contig_id"],
        ascending=[True, True, False, False, False, True],
    )
    best = filtered.drop_duplicates(["barcode", "chain"], keep="first")

    alpha = _chain_table(best, "TRA", "trav", "traj", "cdr3a", "tra")
    beta = _chain_table(best, "TRB", "trbv", "trbj", "cdr3b", "trb")
    paired = alpha.merge(beta, on="barcode", how="inner")
    if paired.empty:
        return pd.DataFrame(columns=DUZAGAC_PAIRED_TCR_COLUMNS)

    paired["raw_clonotype_id"] = paired["trb_raw_clonotype_id"]
    paired = paired.merge(
        _clonotype_table(clonotypes),
        on="raw_clonotype_id",
        how="left",
    )
    paired["sample_accession"] = sample.get("sample_accession", "")
    paired["gex_sample_accession"] = sample.get("gex_sample_accession", "")
    paired["patient_id"] = sample.get("patient_id", "")
    paired["ls_status"] = sample.get("ls_status", "")
    paired["sort_type"] = sample.get("sort_type", "")
    paired["epitope_id"] = sample.get("epitope_id", "")
    paired["cell_id"] = paired["sample_accession"].map(str) + ":" + paired["barcode"]
    paired["sample_clonotype_id"] = (
        paired["sample_accession"].map(str) + ":" + paired["raw_clonotype_id"]
    )
    paired["clonotype_frequency"] = (
        pd.to_numeric(paired["clonotype_frequency"], errors="coerce")
        .fillna(0)
        .astype(int)
    )
    paired["clonotype_proportion"] = pd.to_numeric(
        paired["clonotype_proportion"],
        errors="coerce",
    ).fillna(0.0)

    return paired.loc[:, DUZAGAC_PAIRED_TCR_COLUMNS].sort_values(
        ["sample_accession", "barcode"],
        ignore_index=True,
    )


def summarize_duzagac_paired_tcrs(
    sample_manifest: pd.DataFrame,
    paired_tcrs: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize paired TCR yield per Duzagac VDJ sample."""
    paired_tcrs = paired_tcrs.reindex(columns=DUZAGAC_PAIRED_TCR_COLUMNS)

    rows = []
    for sample in sample_manifest.to_dict("records"):
        pairs = paired_tcrs.loc[
            paired_tcrs["sample_accession"].eq(sample["sample_accession"])
        ]
        rows.append(
            {
                **{column: sample[column] for column in DUZAGAC_SAMPLE_COLUMNS[:6]},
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

    return pd.DataFrame(rows, columns=DUZAGAC_SAMPLE_SUMMARY_COLUMNS)


def build_duzagac_beta_group_matches(
    paired_tcrs: pd.DataFrame,
    beta_groups: pd.DataFrame,
) -> pd.DataFrame:
    """Match Duzagac paired single-cell TCRs to recurrent LS beta groups."""
    if paired_tcrs.empty or beta_groups.empty:
        return pd.DataFrame(columns=DUZAGAC_BETA_GROUP_MATCH_COLUMNS)

    cells = paired_tcrs.copy()
    cells = cells.rename(columns={"epitope_id": "sort_epitope_id"})
    for column in (
        "cell_id",
        "sample_accession",
        "gex_sample_accession",
        "patient_id",
        "ls_status",
        "sort_type",
        "sort_epitope_id",
        "sample_clonotype_id",
        "raw_clonotype_id",
        "cdr3a",
        "trav",
        "traj",
    ):
        cells[column] = cells[column].map(_text)
    _normalize_beta_keys(cells)

    groups = _normalize_beta_group_table(beta_groups)
    matches = cells.merge(groups, on=["cdr3b", "trbv", "trbj"], how="inner")
    if matches.empty:
        return pd.DataFrame(columns=DUZAGAC_BETA_GROUP_MATCH_COLUMNS)

    matches["same_sort_epitope"] = (
        matches["sort_epitope_id"].ne("")
        & matches["sort_epitope_id"].eq(matches["beta_group_epitope_id"])
    )

    return (
        matches.loc[:, DUZAGAC_BETA_GROUP_MATCH_COLUMNS]
        .drop_duplicates()
        .sort_values(
            [
                "sample_accession",
                "cell_id",
                "beta_group_epitope_id",
                "beta_group_id",
            ]
        )
        .reset_index(drop=True)
    )


def summarize_duzagac_beta_group_matches_by_sample(
    sample_summary: pd.DataFrame,
    matches: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize single-cell recurrent-beta matches by Duzagac sample."""
    rows = []
    for sample in sample_summary.to_dict("records"):
        sample_matches = matches.loc[
            matches["sample_accession"].map(_text).eq(_text(sample["sample_accession"]))
        ]
        viral = sample_matches.loc[sample_matches["has_viral_neighbor"].map(_bool)]
        exact = sample_matches.loc[sample_matches["has_exact_viral_cdr3b_reuse"].map(_bool)]
        same_sort_viral = viral.loc[viral["same_sort_epitope"].map(_bool)]
        paired_cell_count = _int(sample.get("paired_cell_count")) or 0

        rows.append(
            {
                "sample_accession": sample["sample_accession"],
                "gex_sample_accession": sample["gex_sample_accession"],
                "patient_id": sample["patient_id"],
                "ls_status": sample["ls_status"],
                "sort_type": sample["sort_type"],
                "epitope_id": _text(sample.get("epitope_id")),
                "paired_cell_count": paired_cell_count,
                "paired_clonotype_count": _int(sample.get("paired_clonotype_count")) or 0,
                "recurrent_match_cells": sample_matches["cell_id"].nunique(),
                "viral_neighbor_match_cells": viral["cell_id"].nunique(),
                "exact_viral_reuse_match_cells": exact["cell_id"].nunique(),
                "same_sort_epitope_viral_neighbor_cells": same_sort_viral[
                    "cell_id"
                ].nunique(),
                "recurrent_match_clonotypes": sample_matches[
                    "sample_clonotype_id"
                ].nunique(),
                "viral_neighbor_match_clonotypes": viral[
                    "sample_clonotype_id"
                ].nunique(),
                "exact_viral_reuse_match_clonotypes": exact[
                    "sample_clonotype_id"
                ].nunique(),
                "recurrent_beta_groups": sample_matches["beta_group_id"].nunique(),
                "viral_neighbor_beta_groups": viral["beta_group_id"].nunique(),
                "exact_viral_reuse_beta_groups": exact["beta_group_id"].nunique(),
                "recurrent_match_cell_fraction": _fraction(
                    sample_matches["cell_id"].nunique(),
                    paired_cell_count,
                ),
                "viral_neighbor_match_cell_fraction": _fraction(
                    viral["cell_id"].nunique(),
                    paired_cell_count,
                ),
            }
        )

    return pd.DataFrame(rows, columns=DUZAGAC_BETA_GROUP_SAMPLE_SUMMARY_COLUMNS)


def summarize_duzagac_beta_group_matches_by_status(
    sample_scores: pd.DataFrame,
) -> pd.DataFrame:
    """Aggregate Duzagac single-cell beta-group scores by LS state and sort."""
    if sample_scores.empty:
        return pd.DataFrame(columns=DUZAGAC_BETA_GROUP_STATUS_SUMMARY_COLUMNS)

    rows = []
    group_columns = ["ls_status", "sort_type", "epitope_id"]
    for group_key, group in sample_scores.groupby(group_columns, dropna=False, sort=True):
        paired_cell_count = int(group["paired_cell_count"].sum())
        viral_neighbor_cells = int(group["viral_neighbor_match_cells"].sum())
        rows.append(
            {
                **dict(zip(group_columns, group_key)),
                "sample_count": int(group["sample_accession"].nunique()),
                "paired_cell_count": paired_cell_count,
                "paired_clonotype_count": int(group["paired_clonotype_count"].sum()),
                "viral_neighbor_positive_samples": int(
                    group["viral_neighbor_match_cells"].gt(0).sum()
                ),
                "recurrent_match_cells": int(group["recurrent_match_cells"].sum()),
                "viral_neighbor_match_cells": viral_neighbor_cells,
                "exact_viral_reuse_match_cells": int(
                    group["exact_viral_reuse_match_cells"].sum()
                ),
                "recurrent_beta_groups": int(group["recurrent_beta_groups"].sum()),
                "viral_neighbor_beta_groups": int(
                    group["viral_neighbor_beta_groups"].sum()
                ),
                "exact_viral_reuse_beta_groups": int(
                    group["exact_viral_reuse_beta_groups"].sum()
                ),
                "viral_neighbor_match_cell_fraction": _fraction(
                    viral_neighbor_cells,
                    paired_cell_count,
                ),
            }
        )

    return pd.DataFrame(rows, columns=DUZAGAC_BETA_GROUP_STATUS_SUMMARY_COLUMNS)


def build_duzagac_antigen_pan_t_enrichment(
    sample_scores: pd.DataFrame,
    matches: pd.DataFrame,
    min_powered_clonotypes: int = DUZAGAC_MIN_POWERED_CLONOTYPES,
) -> pd.DataFrame:
    """Compare target-matched viral-neighbor beta groups against patient pan-T wells."""
    sample_scores = sample_scores.copy()
    matches = matches.reindex(columns=DUZAGAC_BETA_GROUP_MATCH_COLUMNS)
    if sample_scores.empty:
        return pd.DataFrame(columns=DUZAGAC_ANTIGEN_PAN_T_COLUMNS)

    for column in (
        "sample_accession",
        "patient_id",
        "ls_status",
        "sort_type",
        "epitope_id",
    ):
        sample_scores[column] = sample_scores[column].map(_text)

    rows = []
    pan_t_samples = sample_scores.loc[sample_scores["sort_type"].eq("pan_t")]
    antigen_samples = sample_scores.loc[
        sample_scores["sort_type"].eq("antigen_specific")
    ].sort_values(["patient_id", "epitope_id", "sample_accession"])

    for sample in antigen_samples.to_dict("records"):
        patient_id = sample["patient_id"]
        epitope_id = sample["epitope_id"]
        pan_t = pan_t_samples.loc[pan_t_samples["patient_id"].eq(patient_id)]

        antigen_total = _int(sample.get("paired_cell_count")) or 0
        pan_t_total = sum(_int(value) or 0 for value in pan_t["paired_cell_count"])
        antigen_clonotype_total = _int(sample.get("paired_clonotype_count")) or 0
        pan_t_clonotype_total = sum(
            _int(value) or 0 for value in pan_t["paired_clonotype_count"]
        )
        antigen_powered = antigen_clonotype_total >= min_powered_clonotypes
        pan_t_powered = pan_t_clonotype_total >= min_powered_clonotypes

        antigen = _target_sample_matches(
            matches,
            sample_accessions=[sample["sample_accession"]],
            epitope_id=epitope_id,
        )
        pan = _target_sample_matches(
            matches,
            sample_accessions=pan_t["sample_accession"],
            epitope_id=epitope_id,
        )
        antigen_viral = antigen.loc[antigen["has_viral_neighbor"].map(_bool)]
        pan_viral = pan.loc[pan["has_viral_neighbor"].map(_bool)]
        antigen_exact = antigen.loc[antigen["has_exact_viral_cdr3b_reuse"].map(_bool)]
        pan_exact = pan.loc[pan["has_exact_viral_cdr3b_reuse"].map(_bool)]

        antigen_viral_cells = _nunique_text(antigen_viral, "cell_id")
        pan_viral_cells = _nunique_text(pan_viral, "cell_id")
        antigen_viral_clonotypes = _nunique_text(
            antigen_viral,
            "sample_clonotype_id",
        )
        pan_viral_clonotypes = _nunique_text(
            pan_viral,
            "sample_clonotype_id",
        )
        antigen_fraction = _fraction(antigen_viral_cells, antigen_total)
        pan_fraction = _fraction(pan_viral_cells, pan_t_total)
        antigen_clonotype_fraction = _fraction(
            antigen_viral_clonotypes,
            antigen_clonotype_total,
        )
        pan_t_clonotype_fraction = _fraction(
            pan_viral_clonotypes,
            pan_t_clonotype_total,
        )
        odds_ratio = _pseudocount_odds_ratio(
            antigen_viral_cells,
            antigen_total,
            pan_viral_cells,
            pan_t_total,
        )
        clonotype_odds_ratio = _pseudocount_odds_ratio(
            antigen_viral_clonotypes,
            antigen_clonotype_total,
            pan_viral_clonotypes,
            pan_t_clonotype_total,
        )

        rows.append(
            {
                "patient_id": patient_id,
                "ls_status": sample["ls_status"],
                "epitope_id": epitope_id,
                "antigen_sample_accession": sample["sample_accession"],
                "pan_t_sample_accession": ",".join(
                    sorted(pan_t["sample_accession"].map(_text))
                ),
                "antigen_paired_cells": antigen_total,
                "pan_t_paired_cells": pan_t_total,
                "antigen_paired_clonotypes": antigen_clonotype_total,
                "pan_t_paired_clonotypes": pan_t_clonotype_total,
                "min_powered_clonotypes": min_powered_clonotypes,
                "antigen_clonotype_powered": antigen_powered,
                "pan_t_clonotype_powered": pan_t_powered,
                "clonotype_comparison_powered": antigen_powered and pan_t_powered,
                "antigen_viral_neighbor_cells": antigen_viral_cells,
                "pan_t_viral_neighbor_cells": pan_viral_cells,
                "antigen_exact_viral_reuse_cells": _nunique_text(
                    antigen_exact,
                    "cell_id",
                ),
                "pan_t_exact_viral_reuse_cells": _nunique_text(pan_exact, "cell_id"),
                "antigen_viral_neighbor_clonotypes": antigen_viral_clonotypes,
                "pan_t_viral_neighbor_clonotypes": pan_viral_clonotypes,
                "antigen_exact_viral_reuse_clonotypes": _nunique_text(
                    antigen_exact,
                    "sample_clonotype_id",
                ),
                "pan_t_exact_viral_reuse_clonotypes": _nunique_text(
                    pan_exact,
                    "sample_clonotype_id",
                ),
                "antigen_viral_neighbor_beta_groups": _nunique_text(
                    antigen_viral,
                    "beta_group_id",
                ),
                "pan_t_viral_neighbor_beta_groups": _nunique_text(
                    pan_viral,
                    "beta_group_id",
                ),
                "antigen_viral_neighbor_cell_fraction": antigen_fraction,
                "pan_t_viral_neighbor_cell_fraction": pan_fraction,
                "antigen_viral_neighbor_clonotype_fraction": antigen_clonotype_fraction,
                "pan_t_viral_neighbor_clonotype_fraction": pan_t_clonotype_fraction,
                "viral_neighbor_cell_fraction_delta": antigen_fraction - pan_fraction,
                "viral_neighbor_clonotype_fraction_delta": (
                    antigen_clonotype_fraction - pan_t_clonotype_fraction
                ),
                "viral_neighbor_cell_fraction_fold": _pseudocount_fraction_fold(
                    antigen_viral_cells,
                    antigen_total,
                    pan_viral_cells,
                    pan_t_total,
                ),
                "viral_neighbor_clonotype_fraction_fold": _pseudocount_fraction_fold(
                    antigen_viral_clonotypes,
                    antigen_clonotype_total,
                    pan_viral_clonotypes,
                    pan_t_clonotype_total,
                ),
                "viral_neighbor_cell_odds_ratio": odds_ratio,
                "log2_viral_neighbor_cell_odds_ratio": math.log2(odds_ratio),
                "viral_neighbor_clonotype_odds_ratio": clonotype_odds_ratio,
                "log2_viral_neighbor_clonotype_odds_ratio": math.log2(
                    clonotype_odds_ratio
                ),
            }
        )

    return pd.DataFrame(rows, columns=DUZAGAC_ANTIGEN_PAN_T_COLUMNS)


def summarize_duzagac_antigen_pan_t_by_status(
    enrichment: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize powered Duzagac antigen-vs-pan-T comparisons by LS status."""
    if enrichment.empty:
        return pd.DataFrame(columns=DUZAGAC_ANTIGEN_PAN_T_STATUS_COLUMNS)

    table = enrichment.copy()
    for column in (
        "clonotype_comparison_powered",
        "log2_viral_neighbor_clonotype_odds_ratio",
        "log2_viral_neighbor_cell_odds_ratio",
        "antigen_viral_neighbor_cells",
        "pan_t_viral_neighbor_cells",
        "antigen_viral_neighbor_clonotypes",
        "pan_t_viral_neighbor_clonotypes",
    ):
        if column not in table:
            table[column] = False if column.endswith("_powered") else 0

    table["ls_status"] = table["ls_status"].map(_text).replace("", "unknown")
    table["patient_id"] = table["patient_id"].map(_text)
    for column in (
        "log2_viral_neighbor_clonotype_odds_ratio",
        "log2_viral_neighbor_cell_odds_ratio",
        "antigen_viral_neighbor_cells",
        "pan_t_viral_neighbor_cells",
        "antigen_viral_neighbor_clonotypes",
        "pan_t_viral_neighbor_clonotypes",
    ):
        table[column] = pd.to_numeric(table[column], errors="coerce").fillna(0.0)
    table["clonotype_comparison_powered"] = table[
        "clonotype_comparison_powered"
    ].map(_bool)

    rows = []
    for ls_status, group in table.groupby("ls_status", sort=True, dropna=False):
        powered = group.loc[group["clonotype_comparison_powered"]].copy()
        powered_hits = powered.loc[
            powered[
                [
                    "antigen_viral_neighbor_cells",
                    "pan_t_viral_neighbor_cells",
                    "antigen_viral_neighbor_clonotypes",
                    "pan_t_viral_neighbor_clonotypes",
                ]
            ]
            .sum(axis=1)
            .gt(0)
        ]

        rows.append(
            {
                "ls_status": ls_status,
                "patient_count": group["patient_id"]
                .loc[lambda values: values.ne("")]
                .nunique(),
                "powered_patient_count": powered["patient_id"]
                .loc[lambda values: values.ne("")]
                .nunique(),
                "comparison_count": len(group),
                "powered_comparison_count": len(powered),
                "powered_hit_comparison_count": len(powered_hits),
                "positive_powered_clonotype_comparisons": int(
                    powered_hits["log2_viral_neighbor_clonotype_odds_ratio"].gt(0).sum()
                ),
                "positive_powered_cell_comparisons": int(
                    powered_hits["log2_viral_neighbor_cell_odds_ratio"].gt(0).sum()
                ),
                "median_powered_log2_clonotype_odds_ratio": _median_numeric(
                    powered_hits["log2_viral_neighbor_clonotype_odds_ratio"]
                ),
                "median_powered_log2_cell_odds_ratio": _median_numeric(
                    powered_hits["log2_viral_neighbor_cell_odds_ratio"]
                ),
            }
        )

    return pd.DataFrame(rows, columns=DUZAGAC_ANTIGEN_PAN_T_STATUS_COLUMNS)


def build_duzagac_antigen_beta_group_drivers(
    enrichment: pd.DataFrame,
    matches: pd.DataFrame,
) -> pd.DataFrame:
    """Collapse Duzagac antigen-vs-pan-T signal to viral-like beta drivers."""
    if enrichment.empty or matches.empty:
        return pd.DataFrame(columns=DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_COLUMNS)

    comparisons = enrichment.reindex(columns=DUZAGAC_ANTIGEN_PAN_T_COLUMNS).fillna("")
    matches = matches.reindex(columns=DUZAGAC_BETA_GROUP_MATCH_COLUMNS).fillna("")

    rows = []
    for comparison in comparisons.to_dict("records"):
        epitope_id = _text(comparison["epitope_id"])
        antigen_total = _int(comparison["antigen_paired_cells"]) or 0
        pan_t_total = _int(comparison["pan_t_paired_cells"]) or 0

        antigen = _target_sample_matches(
            matches,
            sample_accessions=[_text(comparison["antigen_sample_accession"])],
            epitope_id=epitope_id,
        )
        pan_t = _target_sample_matches(
            matches,
            sample_accessions=_split_accessions(comparison["pan_t_sample_accession"]),
            epitope_id=epitope_id,
        )
        antigen = antigen.loc[antigen["has_viral_neighbor"].map(_bool)].copy()
        pan_t = pan_t.loc[pan_t["has_viral_neighbor"].map(_bool)].copy()

        beta_group_ids = sorted(
            {
                *antigen["beta_group_id"].map(_text),
                *pan_t["beta_group_id"].map(_text),
            }
            - {""}
        )
        for beta_group_id in beta_group_ids:
            antigen_group = antigen.loc[
                antigen["beta_group_id"].map(_text).eq(beta_group_id)
            ]
            pan_t_group = pan_t.loc[
                pan_t["beta_group_id"].map(_text).eq(beta_group_id)
            ]
            driver = antigen_group if not antigen_group.empty else pan_t_group
            driver_row = driver.iloc[0]

            antigen_cells = _nunique_text(antigen_group, "cell_id")
            pan_t_cells = _nunique_text(pan_t_group, "cell_id")
            odds_ratio = _pseudocount_odds_ratio(
                antigen_cells,
                antigen_total,
                pan_t_cells,
                pan_t_total,
            )
            dominant_alpha_beta_cells = _dominant_alpha_beta_cells(antigen_group)

            rows.append(
                {
                    "patient_id": _text(comparison["patient_id"]),
                    "ls_status": _text(comparison["ls_status"]),
                    "epitope_id": epitope_id,
                    "antigen_sample_accession": _text(
                        comparison["antigen_sample_accession"],
                    ),
                    "pan_t_sample_accession": _text(
                        comparison["pan_t_sample_accession"],
                    ),
                    "beta_group_id": beta_group_id,
                    "beta_group_hla": _text(driver_row["beta_group_hla"]),
                    "cdr3b": _text(driver_row["cdr3b"]),
                    "trbv": _text(driver_row["trbv"]),
                    "trbj": _text(driver_row["trbj"]),
                    "best_viral_antigen_species": _text(
                        driver_row["best_viral_antigen_species"],
                    ),
                    "best_viral_epitope": _text(driver_row["best_viral_epitope"]),
                    "viral_neighbor_count": _int(
                        driver_row["viral_neighbor_count"],
                    )
                    or 0,
                    "exact_viral_cdr3b_reuse_count": _int(
                        driver_row["exact_viral_cdr3b_reuse_count"],
                    )
                    or 0,
                    "antigen_match_cells": antigen_cells,
                    "pan_t_match_cells": pan_t_cells,
                    "antigen_match_clonotypes": _nunique_text(
                        antigen_group,
                        "sample_clonotype_id",
                    ),
                    "pan_t_match_clonotypes": _nunique_text(
                        pan_t_group,
                        "sample_clonotype_id",
                    ),
                    "antigen_unique_alpha_beta_count": _nunique_alpha_beta(
                        antigen_group,
                    ),
                    "pan_t_unique_alpha_beta_count": _nunique_alpha_beta(pan_t_group),
                    "antigen_dominant_alpha_beta_cells": dominant_alpha_beta_cells,
                    "antigen_dominant_alpha_beta_fraction": _fraction(
                        dominant_alpha_beta_cells,
                        antigen_cells,
                    ),
                    "antigen_cell_fraction": _fraction(
                        antigen_cells,
                        antigen_total,
                    ),
                    "pan_t_cell_fraction": _fraction(pan_t_cells, pan_t_total),
                    "viral_neighbor_cell_fraction_delta": _fraction(
                        antigen_cells,
                        antigen_total,
                    )
                    - _fraction(pan_t_cells, pan_t_total),
                    "viral_neighbor_cell_fraction_fold": _pseudocount_fraction_fold(
                        antigen_cells,
                        antigen_total,
                        pan_t_cells,
                        pan_t_total,
                    ),
                    "viral_neighbor_cell_odds_ratio": odds_ratio,
                    "log2_viral_neighbor_cell_odds_ratio": math.log2(odds_ratio),
                }
            )

    return pd.DataFrame(rows, columns=DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_COLUMNS).sort_values(
        [
            "patient_id",
            "epitope_id",
            "antigen_match_cells",
            "pan_t_match_cells",
            "beta_group_id",
        ],
        ascending=[True, True, False, True, True],
        ignore_index=True,
    )


def build_duzagac_antigen_beta_group_driver_states(
    drivers: pd.DataFrame,
    matches: pd.DataFrame,
    tcr_states: pd.DataFrame,
) -> pd.DataFrame:
    """Annotate antigen beta-group drivers with Seurat states of matched cells."""
    if drivers.empty:
        return pd.DataFrame(columns=DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_COLUMNS)

    drivers = drivers.reindex(columns=DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_COLUMNS).fillna("")
    matches = matches.reindex(columns=DUZAGAC_BETA_GROUP_MATCH_COLUMNS).fillna("")
    states = (
        tcr_states.reindex(columns=DUZAGAC_TCR_STATE_COLUMNS)
        .loc[:, ["cell_id", "cell_state", "state_joined"]]
        .fillna("")
        .drop_duplicates("cell_id")
    )

    rows = []
    for driver in drivers.to_dict("records"):
        group = _target_sample_matches(
            matches,
            sample_accessions=[driver["antigen_sample_accession"]],
            epitope_id=_text(driver["epitope_id"]),
        )
        group = group.loc[
            group["has_viral_neighbor"].map(_bool)
            & group["beta_group_id"].map(_text).eq(_text(driver["beta_group_id"]))
        ]
        group_states = (
            group.loc[:, ["cell_id"]]
            .drop_duplicates()
            .merge(states, on="cell_id", how="left")
        )
        group_states["cell_state"] = group_states["cell_state"].map(_text)
        group_states["state_joined"] = group_states["state_joined"].map(_bool)
        joined = group_states.loc[
            group_states["state_joined"] & group_states["cell_state"].ne("")
        ]
        state_counts = (
            joined["cell_state"]
            .value_counts()
            .rename_axis("cell_state")
            .reset_index(name="cell_count")
            .sort_values(["cell_count", "cell_state"], ascending=[False, True])
        )
        dominant_state, dominant_count = _top_text_count(
            state_counts.set_index("cell_state")["cell_count"]
        )
        joined_count = int(state_counts["cell_count"].sum())

        rows.append(
            {
                **driver,
                "state_joined_cells": joined_count,
                "state_joined_fraction": _fraction(
                    joined_count,
                    _int(driver["antigen_match_cells"]) or 0,
                ),
                "unique_cell_states": len(state_counts),
                "cell_state_counts": ";".join(
                    f"{row.cell_state}:{int(row.cell_count)}"
                    for row in state_counts.itertuples()
                ),
                "dominant_cell_state": dominant_state,
                "dominant_cell_state_cells": dominant_count,
                "dominant_cell_state_fraction": _fraction(
                    dominant_count,
                    joined_count,
                ),
            }
        )

    return pd.DataFrame(
        rows,
        columns=DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_COLUMNS,
    )


def build_duzagac_antigen_beta_group_driver_state_enrichment(
    drivers: pd.DataFrame,
    matches: pd.DataFrame,
    tcr_states: pd.DataFrame,
) -> pd.DataFrame:
    """Compare each beta driver's dominant state against its antigen well."""
    if drivers.empty:
        return pd.DataFrame(
            columns=DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_ENRICHMENT_COLUMNS
        )

    drivers = drivers.reindex(columns=DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_COLUMNS).fillna("")
    matches = matches.reindex(columns=DUZAGAC_BETA_GROUP_MATCH_COLUMNS).fillna("")
    states = (
        tcr_states.reindex(columns=DUZAGAC_TCR_STATE_COLUMNS)
        .loc[:, ["cell_id", "sample_accession", "cell_state", "state_joined"]]
        .fillna("")
        .drop_duplicates("cell_id")
    )
    states["cell_state"] = states["cell_state"].map(_text)
    states["state_joined"] = states["state_joined"].map(_bool)
    states = states.loc[states["state_joined"] & states["cell_state"].ne("")].copy()

    rows = []
    for driver in drivers.to_dict("records"):
        antigen_sample = _text(driver["antigen_sample_accession"])
        sample_states = states.loc[
            states["sample_accession"].map(_text).eq(antigen_sample)
        ].copy()
        if sample_states.empty:
            rows.append(_empty_driver_state_enrichment_row(driver))
            continue

        group = _target_sample_matches(
            matches,
            sample_accessions=[antigen_sample],
            epitope_id=_text(driver["epitope_id"]),
        )
        driver_cell_ids = set(
            group.loc[
                group["has_viral_neighbor"].map(_bool)
                & group["beta_group_id"].map(_text).eq(_text(driver["beta_group_id"])),
                "cell_id",
            ].map(_text)
        )

        driver_states = sample_states.loc[
            sample_states["cell_id"].map(_text).isin(driver_cell_ids)
        ]
        background_states = sample_states.loc[
            ~sample_states["cell_id"].map(_text).isin(driver_cell_ids)
        ]
        dominant_state, driver_dominant = _top_text_count(
            driver_states["cell_state"].value_counts()
        )
        driver_total = int(driver_states["cell_id"].nunique())
        background_total = int(background_states["cell_id"].nunique())
        if not dominant_state:
            rows.append(_empty_driver_state_enrichment_row(driver, background_total))
            continue

        background_dominant = int(
            background_states["cell_state"].eq(dominant_state).sum()
        )
        odds_ratio = _pseudocount_odds_ratio(
            driver_dominant,
            driver_total,
            background_dominant,
            background_total,
        )
        fisher = fisher_exact(
            [
                [driver_dominant, driver_total - driver_dominant],
                [background_dominant, background_total - background_dominant],
            ],
            alternative="two-sided",
        )

        rows.append(
            {
                **driver,
                "driver_state_joined_cells": driver_total,
                "background_state_joined_cells": background_total,
                "dominant_cell_state": dominant_state,
                "driver_dominant_state_cells": driver_dominant,
                "background_dominant_state_cells": background_dominant,
                "driver_dominant_state_fraction": _fraction(
                    driver_dominant,
                    driver_total,
                ),
                "background_dominant_state_fraction": _fraction(
                    background_dominant,
                    background_total,
                ),
                "dominant_state_pseudocount_odds_ratio": odds_ratio,
                "dominant_state_log2_pseudocount_odds_ratio": math.log2(odds_ratio),
                "dominant_state_fisher_exact_odds_ratio": float(fisher.statistic),
                "dominant_state_fisher_exact_p_value": float(fisher.pvalue),
            }
        )

    return pd.DataFrame(
        rows,
        columns=DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_ENRICHMENT_COLUMNS,
    )


def summarize_duzagac_antigen_beta_group_well_modes(
    driver_states: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize whether each antigen well is clone-dominated or distributed."""
    if driver_states.empty:
        return pd.DataFrame(columns=DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_COLUMNS)

    drivers = driver_states.reindex(
        columns=DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_COLUMNS,
    ).fillna("")
    for column in (
        "antigen_match_cells",
        "state_joined_cells",
        "dominant_cell_state_fraction",
    ):
        drivers[column] = pd.to_numeric(drivers[column], errors="coerce").fillna(0)
    drivers = drivers.loc[drivers["antigen_match_cells"].gt(0)].copy()
    if drivers.empty:
        return pd.DataFrame(columns=DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_COLUMNS)

    rows = []
    group_columns = [
        "patient_id",
        "ls_status",
        "epitope_id",
        "antigen_sample_accession",
    ]
    for group_key, group in drivers.groupby(group_columns, dropna=False, sort=True):
        sample = dict(zip(group_columns, group_key))
        group = group.sort_values(
            ["antigen_match_cells", "beta_group_id"],
            ascending=[False, True],
        )
        dominant = group.iloc[0]
        antigen_counts = [
            int(count)
            for count in group["antigen_match_cells"].tolist()
            if int(count) > 0
        ]
        antigen_cells = sum(antigen_counts)
        state_counts = _sum_state_counts(group["cell_state_counts"])
        beta_entropy = _shannon_entropy(antigen_counts)
        state_entropy = _shannon_entropy(list(state_counts.values()))
        dominant_fraction = _fraction(
            int(dominant["antigen_match_cells"]),
            antigen_cells,
        )

        rows.append(
            {
                **sample,
                "viral_like_beta_groups": int(group["beta_group_id"].nunique()),
                "viral_like_antigen_cells": antigen_cells,
                "state_joined_cells": int(group["state_joined_cells"].sum()),
                "dominant_beta_group_id": _text(dominant["beta_group_id"]),
                "dominant_cdr3b": _text(dominant["cdr3b"]),
                "dominant_best_viral_antigen_species": _text(
                    dominant["best_viral_antigen_species"]
                ),
                "dominant_cell_state": _text(dominant["dominant_cell_state"]),
                "dominant_beta_group_cells": int(dominant["antigen_match_cells"]),
                "dominant_beta_group_cell_fraction": dominant_fraction,
                "dominant_beta_group_state_fraction": float(
                    dominant["dominant_cell_state_fraction"]
                ),
                "unique_dominant_cell_states": int(
                    group["dominant_cell_state"].map(_text).loc[lambda x: x.ne("")].nunique()
                ),
                "cell_state_counts": _format_state_counts(state_counts),
                "beta_group_shannon_entropy": beta_entropy,
                "beta_group_effective_count": math.exp(beta_entropy),
                "state_shannon_entropy": state_entropy,
                "state_effective_count": math.exp(state_entropy),
                "signal_mode": _duzagac_signal_mode(
                    len(antigen_counts),
                    dominant_fraction,
                    math.exp(beta_entropy),
                ),
            }
        )

    return pd.DataFrame(
        rows,
        columns=DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_COLUMNS,
    ).sort_values(
        [
            "dominant_beta_group_cell_fraction",
            "viral_like_antigen_cells",
            "viral_like_beta_groups",
        ],
        ascending=[False, False, False],
        ignore_index=True,
    )


def _empty_driver_state_enrichment_row(
    driver: dict[str, object],
    background_state_joined_cells: int = 0,
) -> dict[str, object]:
    return {
        **driver,
        "driver_state_joined_cells": 0,
        "background_state_joined_cells": background_state_joined_cells,
        "dominant_cell_state": "",
        "driver_dominant_state_cells": 0,
        "background_dominant_state_cells": 0,
        "driver_dominant_state_fraction": 0.0,
        "background_dominant_state_fraction": 0.0,
        "dominant_state_pseudocount_odds_ratio": 0.0,
        "dominant_state_log2_pseudocount_odds_ratio": 0.0,
        "dominant_state_fisher_exact_odds_ratio": 0.0,
        "dominant_state_fisher_exact_p_value": 1.0,
    }


def build_duzagac_gex_state_readiness(
    sample_summary: pd.DataFrame,
    geo_samples: pd.DataFrame,
    supplementary_files: pd.DataFrame,
    raw_dir: Path,
) -> pd.DataFrame:
    """Summarize whether Duzagac paired VDJ samples can be joined to scRNA states."""
    if sample_summary.empty:
        return pd.DataFrame(columns=DUZAGAC_GEX_STATE_READINESS_COLUMNS)

    gex_samples = geo_samples.loc[
        geo_samples["series_accession"].map(_text).eq(DUZAGAC_SCRNA_SERIES)
    ].copy()
    gex_accessions = set(gex_samples["sample_accession"].map(_text))
    gex_supplementary_counts = (
        gex_samples.assign(
            supplementary_file_count=lambda df: pd.to_numeric(
                df.get("supplementary_file_count"),
                errors="coerce",
            ).fillna(0),
        )
        .set_index("sample_accession")["supplementary_file_count"]
        .to_dict()
    )

    seurat_object = _duzagac_seurat_object(supplementary_files, raw_dir)
    rows = []
    for sample in sample_summary.to_dict("records"):
        gex_sample_accession = _text(sample.get("gex_sample_accession"))
        has_gex_sample = gex_sample_accession in gex_accessions
        is_cached = seurat_object["seurat_object_cached"]
        ready = has_gex_sample and is_cached
        rows.append(
            {
                "sample_accession": _text(sample.get("sample_accession")),
                "gex_sample_accession": gex_sample_accession,
                "patient_id": _text(sample.get("patient_id")),
                "ls_status": _text(sample.get("ls_status")),
                "sort_type": _text(sample.get("sort_type")),
                "epitope_id": _text(sample.get("epitope_id")),
                "paired_cell_count": _int(sample.get("paired_cell_count")) or 0,
                "gex_sample_in_geo": has_gex_sample,
                "gex_sample_supplementary_file_count": int(
                    gex_supplementary_counts.get(gex_sample_accession, 0)
                ),
                **seurat_object,
                "ready_for_state_scoring": ready,
                "next_action": _duzagac_state_next_action(
                    has_gex_sample,
                    is_cached,
                    _text(seurat_object["seurat_object_filename"]),
                ),
            }
        )

    return pd.DataFrame(rows, columns=DUZAGAC_GEX_STATE_READINESS_COLUMNS)


def ftp_to_https(url: str) -> str:
    """Prefer HTTPS for NCBI FTP URLs."""
    return url.replace("ftp://ftp.ncbi.nlm.nih.gov/", "https://ftp.ncbi.nlm.nih.gov/", 1)


def resolve_duzagac_seurat_download(readiness: pd.DataFrame) -> tuple[str, Path]:
    """Return the unique Seurat URL and local path from the readiness table."""
    downloads = readiness.fillna("").loc[
        lambda df: df["seurat_object_url"].ne("")
        & df["seurat_object_local_path"].ne(""),
        ["seurat_object_url", "seurat_object_local_path"],
    ].drop_duplicates()

    if downloads.empty:
        raise ValueError("Readiness table does not list a Seurat object")
    if len(downloads) > 1:
        raise ValueError("Readiness table lists multiple Seurat objects")

    row = downloads.iloc[0]
    return ftp_to_https(row["seurat_object_url"]), Path(row["seurat_object_local_path"])


def build_duzagac_gex_sample_bridge(
    paired_tcrs: pd.DataFrame,
    gex_cell_metadata: pd.DataFrame,
) -> pd.DataFrame:
    """Map GEO VDJ samples to Seurat object samples by 10x barcode overlap."""
    if paired_tcrs.empty:
        return pd.DataFrame(columns=DUZAGAC_GEX_SAMPLE_BRIDGE_COLUMNS)

    cells = paired_tcrs.reindex(columns=DUZAGAC_PAIRED_TCR_COLUMNS).fillna("")
    gex = _normalize_gex_cell_metadata(gex_cell_metadata)
    gex_sample_barcodes = {
        sample: set(group["gex_barcode"].map(_text))
        for sample, group in gex.groupby("gex_object_sample", dropna=False)
        if _text(sample)
    }
    gex_sample_labels = (
        gex.loc[:, ["gex_object_sample", "ls_status", "sort_type", "epitope_id"]]
        .drop_duplicates()
        .reset_index(drop=True)
    )

    rows = []
    sample_columns = [
        "sample_accession",
        "gex_sample_accession",
        "patient_id",
        "ls_status",
        "sort_type",
        "epitope_id",
    ]
    for sample in cells.loc[:, sample_columns].drop_duplicates().to_dict("records"):
        sample_accession = _text(sample["sample_accession"])
        barcodes = set(
            cells.loc[cells["sample_accession"].map(_text).eq(sample_accession), "barcode"]
            .map(_text)
            .loc[lambda values: values.ne("")]
        )
        candidates = gex_sample_labels.loc[
            gex_sample_labels["ls_status"].map(_text).eq(_text(sample["ls_status"]))
            & gex_sample_labels["sort_type"].map(_text).eq(_text(sample["sort_type"]))
            & gex_sample_labels["epitope_id"].map(_text).eq(_text(sample["epitope_id"]))
        ]
        overlaps = sorted(
            [
                (
                    _text(candidate["gex_object_sample"]),
                    len(barcodes & gex_sample_barcodes[_text(candidate["gex_object_sample"])]),
                )
                for candidate in candidates.to_dict("records")
            ],
            key=lambda pair: (-pair[1], pair[0]),
        )
        winner, overlap = overlaps[0] if overlaps and overlaps[0][1] > 0 else ("", 0)
        rows.append(
            {
                **sample,
                "gex_object_sample": winner,
                "barcode_overlap": overlap,
                "candidate_gex_object_sample_count": len(overlaps),
                "candidate_gex_object_samples": ";".join(
                    f"{gex_sample}:{count}" for gex_sample, count in overlaps
                ),
                "mapped_to_gex": bool(winner),
            }
        )

    return pd.DataFrame(rows, columns=DUZAGAC_GEX_SAMPLE_BRIDGE_COLUMNS).sort_values(
        ["sort_type", "patient_id", "epitope_id", "sample_accession"],
        ignore_index=True,
    )


def build_duzagac_tcr_state_join(
    paired_tcrs: pd.DataFrame,
    gex_cell_metadata: pd.DataFrame,
) -> pd.DataFrame:
    """Attach Seurat cluster states to paired VDJ cells by resolved 10x barcode."""
    if paired_tcrs.empty:
        return pd.DataFrame(columns=DUZAGAC_TCR_STATE_COLUMNS)

    cells = paired_tcrs.reindex(columns=DUZAGAC_PAIRED_TCR_COLUMNS).fillna("")
    bridge = build_duzagac_gex_sample_bridge(cells, gex_cell_metadata)
    gex = _normalize_gex_cell_metadata(gex_cell_metadata)

    mapped = cells.merge(
        bridge.loc[:, ["sample_accession", "gex_object_sample"]],
        on="sample_accession",
        how="left",
    )
    joined = mapped.merge(
        gex.loc[
            :,
            [
                "gex_object_sample",
                "gex_barcode",
                "seurat_cell_id",
                "seurat_cluster",
                "cell_state",
                "with_tcrseq",
            ],
        ],
        left_on=["gex_object_sample", "barcode"],
        right_on=["gex_object_sample", "gex_barcode"],
        how="left",
    ).drop(columns=["gex_barcode"])

    joined["state_joined"] = joined["seurat_cell_id"].map(_text).ne("")
    for column in ("gex_object_sample", "seurat_cell_id", "seurat_cluster", "cell_state"):
        joined[column] = joined[column].fillna("").map(_text)
    joined["with_tcrseq"] = joined["with_tcrseq"].map(_bool)

    return joined.loc[:, DUZAGAC_TCR_STATE_COLUMNS].sort_values(
        ["sample_accession", "barcode"],
        ignore_index=True,
    )


def summarize_duzagac_tcr_states(
    tcr_states: pd.DataFrame,
    matches: pd.DataFrame,
) -> pd.DataFrame:
    """Count viral-like recurrent-beta cells by Seurat state per sample."""
    if tcr_states.empty:
        return pd.DataFrame(columns=DUZAGAC_TCR_STATE_SUMMARY_COLUMNS)

    states = tcr_states.reindex(columns=DUZAGAC_TCR_STATE_COLUMNS).fillna("").copy()
    match_flags = _duzagac_match_flags_by_cell(matches)
    states = states.merge(match_flags, on="cell_id", how="left")
    for column in (
        "has_recurrent_match",
        "has_viral_neighbor",
        "has_exact_viral_cdr3b_reuse",
    ):
        states[column] = states[column].map(_bool)

    rows = []
    sample_columns = [
        "sample_accession",
        "gex_sample_accession",
        "patient_id",
        "ls_status",
        "sort_type",
        "epitope_id",
    ]
    states["cell_state"] = states["cell_state"].map(_text).replace("", "unjoined")
    for group_key, group in states.groupby([*sample_columns, "cell_state"], sort=True):
        sample = dict(zip([*sample_columns, "cell_state"], group_key))
        sample_total = int(
            states.loc[
                states["sample_accession"].map(_text).eq(_text(sample["sample_accession"]))
            ]["state_joined"].map(_bool).sum()
        )
        joined_count = int(group["state_joined"].map(_bool).sum())
        viral_count = int(group["has_viral_neighbor"].map(_bool).sum())
        rows.append(
            {
                **sample,
                "state_joined_cell_count": joined_count,
                "recurrent_match_cells": int(group["has_recurrent_match"].map(_bool).sum()),
                "viral_neighbor_match_cells": viral_count,
                "exact_viral_reuse_match_cells": int(
                    group["has_exact_viral_cdr3b_reuse"].map(_bool).sum()
                ),
                "state_cell_fraction": _fraction(joined_count, sample_total),
                "state_viral_neighbor_cell_fraction": _fraction(
                    viral_count,
                    joined_count,
                ),
            }
        )

    return pd.DataFrame(rows, columns=DUZAGAC_TCR_STATE_SUMMARY_COLUMNS)


def build_duzagac_tcr_state_enrichment(
    tcr_states: pd.DataFrame,
    matches: pd.DataFrame,
) -> pd.DataFrame:
    """Test whether viral-like recurrent-beta cells skew toward each state."""
    if tcr_states.empty or matches.empty:
        return pd.DataFrame(columns=DUZAGAC_TCR_STATE_ENRICHMENT_COLUMNS)

    states = tcr_states.reindex(columns=DUZAGAC_TCR_STATE_COLUMNS).fillna("").copy()
    flags = _duzagac_match_flags_by_cell(matches)
    states = states.merge(flags, on="cell_id", how="inner")
    states = states.loc[
        states["state_joined"].map(_bool)
        & states["has_recurrent_match"].map(_bool)
    ].copy()
    if states.empty:
        return pd.DataFrame(columns=DUZAGAC_TCR_STATE_ENRICHMENT_COLUMNS)

    states["cell_state"] = states["cell_state"].map(_text)
    states["has_viral_neighbor"] = states["has_viral_neighbor"].map(_bool)
    total_viral = int(states["has_viral_neighbor"].sum())
    total_other = int((~states["has_viral_neighbor"]).sum())

    rows = []
    for cell_state in sorted(states["cell_state"].loc[lambda values: values.ne("")].unique()):
        is_state = states["cell_state"].eq(cell_state)
        is_viral = states["has_viral_neighbor"]
        viral_state = int((is_state & is_viral).sum())
        other_state = int((is_state & ~is_viral).sum())
        odds_ratio = _pseudocount_odds_ratio(
            viral_state,
            total_viral,
            other_state,
            total_other,
        )
        fisher = fisher_exact(
            [
                [viral_state, total_viral - viral_state],
                [other_state, total_other - other_state],
            ],
            alternative="two-sided",
        )
        rows.append(
            {
                "cell_state": cell_state,
                "viral_neighbor_cells": total_viral,
                "other_recurrent_cells": total_other,
                "viral_neighbor_state_cells": viral_state,
                "other_recurrent_state_cells": other_state,
                "viral_neighbor_nonstate_cells": total_viral - viral_state,
                "other_recurrent_nonstate_cells": total_other - other_state,
                "viral_neighbor_state_fraction": _fraction(viral_state, total_viral),
                "other_recurrent_state_fraction": _fraction(other_state, total_other),
                "pseudocount_odds_ratio": odds_ratio,
                "log2_pseudocount_odds_ratio": math.log2(odds_ratio),
                "fisher_exact_odds_ratio": float(fisher.statistic),
                "fisher_exact_p_value": float(fisher.pvalue),
            }
        )

    return pd.DataFrame(rows, columns=DUZAGAC_TCR_STATE_ENRICHMENT_COLUMNS).sort_values(
        "pseudocount_odds_ratio",
        ascending=False,
        ignore_index=True,
    )


def build_duzagac_tcr_clonotype_states(
    tcr_states: pd.DataFrame,
    matches: pd.DataFrame,
) -> pd.DataFrame:
    """Collapse joined Duzagac VDJ cells to one row per sample clonotype."""
    if tcr_states.empty:
        return pd.DataFrame(columns=DUZAGAC_TCR_CLONOTYPE_STATE_COLUMNS)

    states = tcr_states.reindex(columns=DUZAGAC_TCR_STATE_COLUMNS).fillna("").copy()
    flags = _duzagac_match_flags_by_cell(matches)
    states = states.merge(flags, on="cell_id", how="left")
    for column in (
        "state_joined",
        "has_recurrent_match",
        "has_viral_neighbor",
        "has_exact_viral_cdr3b_reuse",
    ):
        states[column] = states[column].map(_bool)
    states["cell_state"] = states["cell_state"].map(_text)

    group_columns = [
        "sample_accession",
        "gex_sample_accession",
        "patient_id",
        "ls_status",
        "sort_type",
        "epitope_id",
        "sample_clonotype_id",
        "raw_clonotype_id",
    ]
    rows = []
    for group_key, group in states.groupby(group_columns, dropna=False, sort=True):
        sample = dict(zip(group_columns, group_key))
        joined = group.loc[group["state_joined"]]
        state_counts = joined["cell_state"].loc[lambda values: values.ne("")].value_counts()
        dominant_state, dominant_state_count = _top_text_count(state_counts)
        joined_count = int(group["state_joined"].sum())
        rows.append(
            {
                **sample,
                "paired_cell_count": int(group["cell_id"].nunique()),
                "state_joined_cell_count": joined_count,
                "recurrent_match_cells": int(group["has_recurrent_match"].sum()),
                "viral_neighbor_match_cells": int(group["has_viral_neighbor"].sum()),
                "exact_viral_reuse_match_cells": int(
                    group["has_exact_viral_cdr3b_reuse"].sum()
                ),
                "has_recurrent_match": bool(group["has_recurrent_match"].any()),
                "has_viral_neighbor": bool(group["has_viral_neighbor"].any()),
                "has_exact_viral_cdr3b_reuse": bool(
                    group["has_exact_viral_cdr3b_reuse"].any()
                ),
                "cell_states": ";".join(sorted(set(state_counts.index))),
                "dominant_cell_state": dominant_state,
                "dominant_cell_state_count": dominant_state_count,
                "dominant_cell_state_fraction": _fraction(
                    dominant_state_count,
                    joined_count,
                ),
            }
        )

    return pd.DataFrame(rows, columns=DUZAGAC_TCR_CLONOTYPE_STATE_COLUMNS)


def build_duzagac_tcr_clonotype_state_enrichment(
    clonotype_states: pd.DataFrame,
) -> pd.DataFrame:
    """Compare dominant states for viral-like and other recurrent clonotypes."""
    if clonotype_states.empty:
        return pd.DataFrame(columns=DUZAGAC_TCR_CLONOTYPE_STATE_ENRICHMENT_COLUMNS)

    clonotypes = clonotype_states.reindex(
        columns=DUZAGAC_TCR_CLONOTYPE_STATE_COLUMNS,
    ).fillna("")
    clonotypes = clonotypes.loc[
        clonotypes["has_recurrent_match"].map(_bool)
        & clonotypes["dominant_cell_state"].map(_text).ne("")
    ].copy()
    if clonotypes.empty:
        return pd.DataFrame(columns=DUZAGAC_TCR_CLONOTYPE_STATE_ENRICHMENT_COLUMNS)

    clonotypes["has_viral_neighbor"] = clonotypes["has_viral_neighbor"].map(_bool)
    total_viral = int(clonotypes["has_viral_neighbor"].sum())
    total_other = int((~clonotypes["has_viral_neighbor"]).sum())

    rows = []
    for cell_state in sorted(clonotypes["dominant_cell_state"].map(_text).unique()):
        is_state = clonotypes["dominant_cell_state"].map(_text).eq(cell_state)
        is_viral = clonotypes["has_viral_neighbor"]
        viral_state = int((is_state & is_viral).sum())
        other_state = int((is_state & ~is_viral).sum())
        odds_ratio = _pseudocount_odds_ratio(
            viral_state,
            total_viral,
            other_state,
            total_other,
        )
        fisher = fisher_exact(
            [
                [viral_state, total_viral - viral_state],
                [other_state, total_other - other_state],
            ],
            alternative="two-sided",
        )
        rows.append(
            {
                "dominant_cell_state": cell_state,
                "viral_neighbor_clonotypes": total_viral,
                "other_recurrent_clonotypes": total_other,
                "viral_neighbor_state_clonotypes": viral_state,
                "other_recurrent_state_clonotypes": other_state,
                "viral_neighbor_nonstate_clonotypes": total_viral - viral_state,
                "other_recurrent_nonstate_clonotypes": total_other - other_state,
                "viral_neighbor_state_fraction": _fraction(viral_state, total_viral),
                "other_recurrent_state_fraction": _fraction(other_state, total_other),
                "pseudocount_odds_ratio": odds_ratio,
                "log2_pseudocount_odds_ratio": math.log2(odds_ratio),
                "fisher_exact_odds_ratio": float(fisher.statistic),
                "fisher_exact_p_value": float(fisher.pvalue),
            }
        )

    return pd.DataFrame(
        rows,
        columns=DUZAGAC_TCR_CLONOTYPE_STATE_ENRICHMENT_COLUMNS,
    ).sort_values(
        "pseudocount_odds_ratio",
        ascending=False,
        ignore_index=True,
    )


def _normalize_gex_cell_metadata(gex_cell_metadata: pd.DataFrame) -> pd.DataFrame:
    metadata = gex_cell_metadata.copy()
    if "seurat_cell_id" not in metadata:
        metadata["seurat_cell_id"] = metadata.get("id", "")

    for column in (
        "Type",
        "Type_2",
        "Status",
        "seurat_clusters",
        "Cluster_Short_Name",
        "with_TCRseq",
    ):
        if column not in metadata:
            metadata[column] = ""

    parsed = pd.DataFrame(
        [_parse_seurat_cell_id(value) for value in metadata["seurat_cell_id"]],
        index=metadata.index,
    )
    if parsed.empty:
        parsed = pd.DataFrame(columns=["gex_object_sample", "gex_barcode"])

    metadata = pd.concat([metadata, parsed], axis=1)
    metadata["epitope_id"] = metadata["Type"].map(_normalize_gex_epitope_id)
    metadata["sort_type"] = metadata["Type_2"].map(_normalize_gex_sort_type)
    metadata["ls_status"] = metadata["Status"].map(_text)
    metadata["seurat_cluster"] = metadata["seurat_clusters"].map(_text)
    metadata["cell_state"] = metadata["Cluster_Short_Name"].map(_text)
    metadata["with_tcrseq"] = metadata["with_TCRseq"].map(_bool)

    return (
        metadata.loc[
            metadata["gex_object_sample"].map(_text).ne("")
            & metadata["gex_barcode"].map(_text).ne(""),
            [
                "gex_object_sample",
                "gex_barcode",
                "seurat_cell_id",
                "ls_status",
                "sort_type",
                "epitope_id",
                "seurat_cluster",
                "cell_state",
                "with_tcrseq",
            ],
        ]
        .drop_duplicates(["gex_object_sample", "gex_barcode"])
        .reset_index(drop=True)
    )


def _parse_seurat_cell_id(value: object) -> dict[str, str]:
    match = SEURAT_CELL_ID_RE.match(_text(value))
    if match is None:
        return {"gex_object_sample": "", "gex_barcode": ""}

    return {
        "gex_object_sample": match.group("sample"),
        "gex_barcode": match.group("barcode"),
    }


def _normalize_gex_epitope_id(value: object) -> str:
    epitope_id = normalize_epitope_id(value)
    return "" if epitope_id.upper() == "PAN" else epitope_id


def _normalize_gex_sort_type(value: object) -> str:
    text = _text(value).upper()
    if text == "SPECIFIC":
        return "antigen_specific"
    if text == "PAN":
        return "pan_t"
    return _text(value).lower()


def _duzagac_match_flags_by_cell(matches: pd.DataFrame) -> pd.DataFrame:
    matches = matches.reindex(columns=DUZAGAC_BETA_GROUP_MATCH_COLUMNS).fillna("")
    if matches.empty:
        return pd.DataFrame(
            columns=[
                "cell_id",
                "has_recurrent_match",
                "has_viral_neighbor",
                "has_exact_viral_cdr3b_reuse",
            ]
        )

    matches["cell_id"] = matches["cell_id"].map(_text)
    matches["has_recurrent_match"] = matches["beta_group_id"].map(_text).ne("")
    matches["has_viral_neighbor"] = matches["has_viral_neighbor"].map(_bool)
    matches["has_exact_viral_cdr3b_reuse"] = matches[
        "has_exact_viral_cdr3b_reuse"
    ].map(_bool)
    return (
        matches.loc[matches["cell_id"].ne("")]
        .groupby("cell_id", as_index=False)
        .agg(
            has_recurrent_match=("has_recurrent_match", "any"),
            has_viral_neighbor=("has_viral_neighbor", "any"),
            has_exact_viral_cdr3b_reuse=("has_exact_viral_cdr3b_reuse", "any"),
        )
    )


def _parse_sample_title(title: object) -> dict[str, str]:
    match = SAMPLE_TITLE_RE.match(_text(title))
    if match is None:
        raise ValueError(f"Could not parse Duzagac sample title: {title!r}")

    patient_id = match.group("patient_id")
    sort_label = match.group("sort_label")
    if sort_label == PAN_T_LABEL:
        sort_type = "pan_t"
        epitope_id = ""
    elif sort_label.endswith(ANTIGEN_SUFFIX):
        sort_type = "antigen_specific"
        epitope_id = normalize_epitope_id(sort_label.removesuffix(ANTIGEN_SUFFIX))
    else:
        raise ValueError(f"Could not parse Duzagac sort label: {sort_label!r}")

    return {
        "patient_id": patient_id,
        "ls_status": "Previvor" if patient_id.startswith("P") else "Survivor",
        "sort_type": sort_type,
        "epitope_id": epitope_id,
    }


def _duzagac_seurat_object(
    supplementary_files: pd.DataFrame,
    raw_dir: Path,
) -> dict[str, object]:
    files = supplementary_files.loc[
        supplementary_files["series_accession"].map(_text).eq(DUZAGAC_SCRNA_SERIES)
        & supplementary_files["record_type"].map(_text).eq("series")
        & supplementary_files["filename"].map(_text).str.endswith(".RDS")
    ]

    if files.empty:
        return {
            "seurat_object_filename": "",
            "seurat_object_url": "",
            "seurat_object_local_path": "",
            "seurat_object_cached": False,
        }

    row = files.iloc[0]
    filename = _text(row["filename"])
    local_path = raw_dir / filename
    return {
        "seurat_object_filename": filename,
        "seurat_object_url": _text(row["url"]),
        "seurat_object_local_path": str(local_path),
        "seurat_object_cached": local_path.exists(),
    }


def _duzagac_state_next_action(
    has_gex_sample: bool,
    is_cached: bool,
    seurat_filename: str,
) -> str:
    if not seurat_filename:
        return "Add GSE313248 Seurat object to the GEO supplementary inventory"
    if not has_gex_sample:
        return "Recover the matching GSE313248 gene-expression sample"
    if not is_cached:
        return f"Download {seurat_filename}"
    return "Extract Seurat metadata and score T cell states"


def _gex_sample_lookup(samples: pd.DataFrame) -> dict[tuple[str, str, str], str]:
    gex = samples.loc[samples["series_accession"].eq(DUZAGAC_SCRNA_SERIES)]
    return {
        _sample_key(row): row["sample_accession"]
        for row in gex.to_dict("records")
    }


def _sample_key(row: dict[str, object]) -> tuple[str, str, str]:
    return (_text(row["patient_id"]), _text(row["sort_type"]), _text(row["epitope_id"]))


def _vdj_file_lookup(supplementary_files: pd.DataFrame) -> dict[str, dict[str, str]]:
    lookup: dict[str, dict[str, str]] = {}
    for row in supplementary_files.to_dict("records"):
        if row.get("series_accession") != DUZAGAC_SCTCR_SERIES:
            continue

        filename = _text(row.get("filename"))
        sample_accession = _text(row.get("sample_accession"))
        if filename.endswith("_clonotypes.csv.gz"):
            lookup.setdefault(sample_accession, {})["clonotypes_file"] = filename
        if filename.endswith("_filtered_contig_annotations.csv.gz"):
            lookup.setdefault(sample_accession, {})["contigs_file"] = filename

    return lookup


def _required_raw_path(raw_dir: Path, filename: object) -> Path:
    path = raw_dir / _text(filename)
    if not path.exists():
        raise FileNotFoundError(f"Missing Duzagac 10x VDJ file: {path}")
    return path


def _normalize_beta_group_table(beta_groups: pd.DataFrame) -> pd.DataFrame:
    groups = beta_groups.copy()
    for column in DUZAGAC_BETA_GROUP_COLUMNS:
        if column not in groups:
            groups[column] = False if column.startswith("has_") else ""

    groups = groups.loc[:, DUZAGAC_BETA_GROUP_COLUMNS].rename(
        columns={
            "epitope_id": "beta_group_epitope_id",
            "hla": "beta_group_hla",
        }
    )
    for column in (
        "beta_group_id",
        "beta_group_epitope_id",
        "beta_group_hla",
        "unique_viral_species",
        "best_viral_antigen_species",
        "best_viral_epitope",
    ):
        groups[column] = groups[column].map(_text)
    _normalize_beta_keys(groups)

    for column in ("has_viral_neighbor", "has_exact_viral_cdr3b_reuse"):
        groups[column] = groups[column].map(_bool)
    for column in ("viral_neighbor_count", "exact_viral_cdr3b_reuse_count"):
        groups[column] = pd.to_numeric(groups[column], errors="coerce").fillna(0).astype(int)

    return groups.loc[
        groups["beta_group_id"].ne("")
        & groups[["cdr3b", "trbv", "trbj"]].ne("").all(axis=1)
    ].drop_duplicates()


def _target_sample_matches(
    matches: pd.DataFrame,
    sample_accessions: pd.Series | list[str],
    epitope_id: str,
) -> pd.DataFrame:
    accession_set = {_text(accession) for accession in sample_accessions}
    accession_set.discard("")
    if not accession_set:
        return matches.iloc[0:0]

    return matches.loc[
        matches["sample_accession"].map(_text).isin(accession_set)
        & matches["beta_group_epitope_id"].map(_text).eq(epitope_id)
    ]


def _nunique_text(table: pd.DataFrame, column: str) -> int:
    if table.empty:
        return 0

    return int(table[column].map(_text).loc[lambda values: values.ne("")].nunique())


def _nunique_alpha_beta(table: pd.DataFrame) -> int:
    if table.empty:
        return 0

    columns = ["cdr3a", "trav", "traj", "cdr3b", "trbv", "trbj"]
    return int(table.loc[:, columns].map(_text).drop_duplicates().shape[0])


def _dominant_alpha_beta_cells(table: pd.DataFrame) -> int:
    if table.empty:
        return 0

    columns = ["cdr3a", "trav", "traj", "cdr3b", "trbv", "trbj"]
    counts = (
        table.drop_duplicates(["cell_id", *columns])
        .groupby(columns, dropna=False)["cell_id"]
        .nunique()
    )
    if counts.empty:
        return 0

    return int(counts.max())


def _split_accessions(value: object) -> list[str]:
    return [_text(accession) for accession in _text(value).split(",") if _text(accession)]


def _pseudocount_fraction_fold(
    antigen_cells: int,
    antigen_total: int,
    pan_t_cells: int,
    pan_t_total: int,
) -> float:
    return ((antigen_cells + 0.5) / (antigen_total + 1)) / (
        (pan_t_cells + 0.5) / (pan_t_total + 1)
    )


def _pseudocount_odds_ratio(
    antigen_cells: int,
    antigen_total: int,
    pan_t_cells: int,
    pan_t_total: int,
) -> float:
    return ((antigen_cells + 0.5) * (pan_t_total - pan_t_cells + 0.5)) / (
        (antigen_total - antigen_cells + 0.5) * (pan_t_cells + 0.5)
    )


def _chain_table(
    contigs: pd.DataFrame,
    chain: str,
    v_column: str,
    j_column: str,
    cdr3_column: str,
    prefix: str,
) -> pd.DataFrame:
    rows = contigs.loc[contigs["chain"].eq(chain)].copy()
    rows[v_column] = rows["v_gene"].map(_clean_tcr_gene)
    rows[j_column] = rows["j_gene"].map(_clean_tcr_gene)
    rows[cdr3_column] = rows["cdr3"].map(_clean_cdr3)

    return rows.rename(
        columns={
            "umis": f"{prefix}_umis",
            "reads": f"{prefix}_reads",
            "raw_clonotype_id": f"{prefix}_raw_clonotype_id",
        }
    ).loc[
        :,
        [
            "barcode",
            v_column,
            j_column,
            cdr3_column,
            f"{prefix}_umis",
            f"{prefix}_reads",
            f"{prefix}_raw_clonotype_id",
        ],
    ]


def _normalize_beta_keys(table: pd.DataFrame) -> None:
    table["cdr3b"] = table["cdr3b"].map(_clean_cdr3)
    table["trbv"] = table["trbv"].map(_clean_tcr_gene)
    table["trbj"] = table["trbj"].map(_clean_tcr_gene)


def _clonotype_table(clonotypes: pd.DataFrame) -> pd.DataFrame:
    if clonotypes.empty:
        return pd.DataFrame(
            columns=[
                "raw_clonotype_id",
                "clonotype_frequency",
                "clonotype_proportion",
            ]
        )

    return clonotypes.rename(
        columns={
            "clonotype_id": "raw_clonotype_id",
            "frequency": "clonotype_frequency",
            "proportion": "clonotype_proportion",
        }
    ).loc[
        :,
        [
            "raw_clonotype_id",
            "clonotype_frequency",
            "clonotype_proportion",
        ],
    ]


def _top_clonotype_cell_count(pairs: pd.DataFrame) -> int:
    if pairs.empty:
        return 0
    return int(pairs.groupby("raw_clonotype_id").size().max())


def _top_text_count(counts: pd.Series) -> tuple[str, int]:
    if counts.empty:
        return "", 0

    top_count = int(counts.max())
    return min(counts.loc[counts.eq(top_count)].index), top_count


def _top_clonotype_cell_fraction(pairs: pd.DataFrame) -> float:
    if pairs.empty:
        return 0.0
    return _top_clonotype_cell_count(pairs) / len(pairs)


def _fraction(numerator: int, denominator: int) -> float:
    if denominator <= 0:
        return 0.0

    return numerator / denominator


def _median_numeric(values: pd.Series) -> float:
    numeric = pd.to_numeric(values, errors="coerce").dropna()
    if numeric.empty:
        return 0.0

    return float(numeric.median())


def _sum_state_counts(values: pd.Series) -> dict[str, int]:
    totals: dict[str, int] = {}
    for value in values:
        for field in _text(value).split(";"):
            state, sep, count = field.rpartition(":")
            if not sep:
                continue
            parsed = _int(count) or 0
            if state and parsed > 0:
                totals[state] = totals.get(state, 0) + parsed

    return totals


def _format_state_counts(counts: dict[str, int]) -> str:
    ordered = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    return ";".join(f"{state}:{count}" for state, count in ordered)


def _shannon_entropy(counts: list[int]) -> float:
    total = sum(count for count in counts if count > 0)
    if total <= 0:
        return 0.0

    return -sum(
        (count / total) * math.log(count / total)
        for count in counts
        if count > 0
    )


def _duzagac_signal_mode(
    beta_group_count: int,
    top_fraction: float,
    effective_beta_groups: float,
) -> str:
    if top_fraction >= 0.75:
        return "clone_dominated"
    if beta_group_count >= 3 and effective_beta_groups >= 2:
        return "distributed"
    return "oligoclonal"


def _clean_cdr3(value: object) -> str:
    text = _text(value)
    return normalize_cdr3(text) if text else ""


def _clean_tcr_gene(value: object) -> str:
    text = _text(value)
    if text.lower() in {"", "none", "nan"}:
        return ""
    return normalize_tcr_gene(text)


def _bool(value: object) -> bool:
    if isinstance(value, bool):
        return value

    return _text(value).lower() in {"true", "1", "yes"}


def _int(value: object) -> int | None:
    if pd.isna(value) or _text(value) == "":
        return None

    return int(float(value))


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
