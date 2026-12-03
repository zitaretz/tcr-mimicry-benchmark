"""Deng/Vilar Lynch syndrome bulk TCRseq archive helpers."""

from __future__ import annotations

import hashlib
import math
import random
import re
import zipfile
from collections.abc import Iterable
from pathlib import Path

import pandas as pd
import requests
from sklearn.cluster import AgglomerativeClustering

from tcrmimicry.tcr import normalize_cdr3, normalize_tcr_gene

DENG_ARCHIVE_MEMBER_RE = re.compile(
    r"^AB-TCR_ALL_277_samples/(?P<sample_id>(?P<sample_prefix>AC|C|P|S)_ABDL\d+)\.tsv$"
)

DENG_ZENODO_COLUMNS = (
    "record_id",
    "doi",
    "title",
    "file_key",
    "size_bytes",
    "checksum_md5",
    "url",
    "license",
)

DENG_ARCHIVE_FILE_COLUMNS = (
    "archive_member",
    "sample_id",
    "sample_prefix",
    "compressed_size_bytes",
    "uncompressed_size_bytes",
    "compression_method",
)

DENG_SAMPLE_COLUMNS = (
    "sample_id",
    "sample_prefix",
    "archive_member",
    "compressed_size_bytes",
    "uncompressed_size_bytes",
)

DENG_SAMPLE_METADATA_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41467-026-71243-z/MediaObjects/"
    "41467_2026_71243_MOESM14_ESM.xlsx"
)

DENG_SAMPLE_METADATA_SHEET = "Supplementary Data 12"

DENG_SAMPLE_METADATA_COLUMNS = (
    "sample_id",
    "sample_prefix",
    "input_material",
    "institution",
    "age",
    "cohort_status",
    "mmrd_cancer_type",
    "gender",
    "race",
    "mmr_gene",
    "dna_mutation",
    "vital_status",
    "hla_a_1",
    "hla_a_2",
    "hla_b_1",
    "hla_b_2",
    "hla_c_1",
    "hla_c_2",
    "hla_dqa1_1",
    "hla_dqa1_2",
    "hla_dqb1_1",
    "hla_dqb1_2",
    "hla_dpa1_1",
    "hla_dpa1_2",
    "hla_dpb1_1",
    "hla_dpb1_2",
)

DENG_TCR_BETA_COLUMNS = (
    "sample_id",
    "cdr3b",
    "trbv",
    "trbj",
    "templates",
    "seq_reads",
    "frequency",
    "productive_frequency",
)

DENG_BETA_MATCH_KEY_COLUMNS = ("cdr3b", "trbv", "trbj")

DENG_BETA_ATLAS_COLUMNS = (
    "beta_group_id",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
)

DENG_VDJDB_VIRAL_BETA_COLUMNS = DENG_BETA_MATCH_KEY_COLUMNS

DENG_BETA_ATLAS_SAMPLE_BURDEN_COLUMNS = (
    "sample_id",
    "sample_prefix",
    "productive_beta_rows",
    "productive_templates",
    "productive_seq_reads",
    "recurrent_ls_beta_rows",
    "recurrent_ls_beta_templates",
    "recurrent_ls_beta_groups",
    "recurrent_ls_epitopes",
    "recurrent_ls_beta_rows_per_million",
    "recurrent_ls_beta_template_fraction",
    "viral_neighbor_ls_beta_rows",
    "viral_neighbor_ls_beta_templates",
    "viral_neighbor_ls_beta_groups",
    "viral_neighbor_ls_epitopes",
    "viral_neighbor_ls_beta_rows_per_million",
    "viral_neighbor_ls_beta_template_fraction",
    "exact_viral_reuse_ls_beta_rows",
    "exact_viral_reuse_ls_beta_templates",
    "exact_viral_reuse_ls_beta_groups",
    "exact_viral_reuse_ls_epitopes",
    "exact_viral_reuse_ls_beta_rows_per_million",
    "exact_viral_reuse_ls_beta_template_fraction",
    "vdjdb_viral_beta_rows",
    "vdjdb_viral_beta_templates",
    "vdjdb_viral_beta_rows_per_million",
    "vdjdb_viral_beta_template_fraction",
)

DENG_BETA_ATLAS_COHORT_BURDEN_COLUMNS = (
    *DENG_BETA_ATLAS_SAMPLE_BURDEN_COLUMNS,
    *DENG_SAMPLE_METADATA_COLUMNS[2:],
)

DENG_BETA_ATLAS_COHORT_SUMMARY_COLUMNS = (
    "cohort_status",
    "input_material",
    "sample_count",
    "recurrent_ls_positive_samples",
    "viral_neighbor_ls_positive_samples",
    "exact_viral_reuse_ls_positive_samples",
    "recurrent_ls_beta_rows",
    "viral_neighbor_ls_beta_rows",
    "exact_viral_reuse_ls_beta_rows",
    "recurrent_ls_beta_rows_per_million_median",
    "viral_neighbor_ls_beta_rows_per_million_median",
    "exact_viral_reuse_ls_beta_rows_per_million_median",
    "vdjdb_viral_beta_rows_per_million_median",
)

DENG_BETA_ATLAS_HLA_MATCH_COLUMNS = (
    "sample_id",
    "input_material",
    "cohort_status",
    "cdr3b",
    "trbv",
    "trbj",
    "templates",
    "seq_reads",
    "beta_group_id",
    "epitope_id",
    "hla",
    "donor_has_hla",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "hla_a_1",
    "hla_a_2",
    "hla_b_1",
    "hla_b_2",
)

DENG_BETA_ATLAS_HLA_COMPATIBLE_COLUMNS = (
    "hla_compatible_recurrent_ls_beta_rows",
    "hla_compatible_recurrent_ls_beta_templates",
    "hla_compatible_recurrent_ls_beta_groups",
    "hla_compatible_recurrent_ls_epitopes",
    "hla_compatible_recurrent_ls_beta_rows_per_million",
    "hla_compatible_recurrent_ls_beta_template_fraction",
    "hla_compatible_viral_neighbor_ls_beta_rows",
    "hla_compatible_viral_neighbor_ls_beta_templates",
    "hla_compatible_viral_neighbor_ls_beta_groups",
    "hla_compatible_viral_neighbor_ls_epitopes",
    "hla_compatible_viral_neighbor_ls_beta_rows_per_million",
    "hla_compatible_viral_neighbor_ls_beta_template_fraction",
    "hla_compatible_exact_viral_reuse_ls_beta_rows",
    "hla_compatible_exact_viral_reuse_ls_beta_templates",
    "hla_compatible_exact_viral_reuse_ls_beta_groups",
    "hla_compatible_exact_viral_reuse_ls_epitopes",
    "hla_compatible_exact_viral_reuse_ls_beta_rows_per_million",
    "hla_compatible_exact_viral_reuse_ls_beta_template_fraction",
)

DENG_BETA_ATLAS_HLA_COMPATIBLE_BURDEN_COLUMNS = (
    *DENG_BETA_ATLAS_SAMPLE_BURDEN_COLUMNS[:23],
    *DENG_BETA_ATLAS_HLA_COMPATIBLE_COLUMNS,
    *DENG_BETA_ATLAS_SAMPLE_BURDEN_COLUMNS[23:],
    *DENG_SAMPLE_METADATA_COLUMNS[2:],
)

DENG_BETA_ATLAS_HLA_COMPATIBLE_COHORT_SUMMARY_COLUMNS = (
    *DENG_BETA_ATLAS_COHORT_SUMMARY_COLUMNS,
    "hla_compatible_recurrent_ls_positive_samples",
    "hla_compatible_viral_neighbor_ls_positive_samples",
    "hla_compatible_exact_viral_reuse_ls_positive_samples",
    "hla_compatible_recurrent_ls_beta_rows",
    "hla_compatible_viral_neighbor_ls_beta_rows",
    "hla_compatible_exact_viral_reuse_ls_beta_rows",
    "hla_compatible_recurrent_ls_beta_rows_per_million_median",
    "hla_compatible_viral_neighbor_ls_beta_rows_per_million_median",
    "hla_compatible_exact_viral_reuse_ls_beta_rows_per_million_median",
)

DENG_BETA_ATLAS_HLA_EPITOPE_SUMMARY_COLUMNS = (
    "epitope_id",
    "hla",
    "hla_compatible_match_rows",
    "viral_neighbor_match_rows",
    "exact_viral_reuse_match_rows",
    "templates",
    "beta_group_count",
    "sample_count",
    "blood_sample_count",
    "pbmc_sample_count",
    "control_sample_count",
    "previvor_sample_count",
    "survivor_sample_count",
    "match_row_fraction",
    "viral_neighbor_match_row_fraction",
)

DENG_BETA_ATLAS_HLA_COHORT_EPITOPE_COLUMNS = (
    "epitope_id",
    "hla",
    "cohort_status",
    "input_material",
    "cohort_sample_count",
    "positive_sample_count",
    "positive_sample_fraction",
    "hla_compatible_match_rows",
    "viral_neighbor_match_rows",
    "exact_viral_reuse_match_rows",
    "templates",
)

DENG_BETA_ATLAS_HLA_BETA_GROUP_COLUMNS = (
    "beta_group_id",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "hla_compatible_match_rows",
    "viral_neighbor_match_rows",
    "exact_viral_reuse_match_rows",
    "templates",
    "sample_count",
    "blood_sample_count",
    "pbmc_sample_count",
    "control_sample_count",
    "previvor_sample_count",
    "survivor_sample_count",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "exact_viral_cdr3b_reuse_count",
    "viral_neighbor_count",
    "unique_viral_species",
    "nearest_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "best_peptide_edit_similarity",
    "best_viral_antigen_species",
    "best_viral_epitope",
    "structure_ready_candidate_count",
    "boltz_succeeded_candidate_count",
    "modeled_viral_species",
)

DENG_SPECIFICITY_PROFILE_COLUMNS = (
    "sample_id",
    "cohort_status",
    "input_material",
    "productive_beta_rows",
    "productive_templates",
    "rarefaction_depth",
    "beta_group_id",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "donor_has_hla",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "has_boltz_model",
    "hla_compatible_match_rows",
    "hla_compatible_templates",
    "viral_neighbor_match_rows",
    "viral_neighbor_templates",
    "exact_viral_reuse_match_rows",
    "exact_viral_reuse_templates",
    "boltz_modeled_viral_neighbor_match_rows",
    "rarefied_match_probability",
    "rarefied_viral_neighbor_match_probability",
)

DENG_SPECIFICITY_EPITOPE_COLUMNS = (
    "sample_id",
    "cohort_status",
    "input_material",
    "productive_beta_rows",
    "productive_templates",
    "rarefaction_depth",
    "epitope_id",
    "hla",
    "donor_has_hla",
    "hla_compatible_beta_group_universe",
    "hla_compatible_match_rows",
    "hla_compatible_templates",
    "hla_compatible_beta_groups",
    "viral_neighbor_match_rows",
    "viral_neighbor_templates",
    "viral_neighbor_beta_groups",
    "exact_viral_reuse_match_rows",
    "exact_viral_reuse_templates",
    "exact_viral_reuse_beta_groups",
    "boltz_modeled_viral_neighbor_beta_groups",
    "rarefied_beta_groups",
    "rarefied_viral_neighbor_beta_groups",
    "viral_neighbor_rows_per_million",
    "viral_neighbor_template_fraction",
)

DENG_SPECIFICITY_SAMPLE_COLUMNS = (
    "sample_id",
    "cohort_status",
    "input_material",
    "productive_beta_rows",
    "productive_templates",
    "rarefaction_depth",
    "hla_compatible_epitope_universe",
    "hla_compatible_beta_group_universe",
    "hla_compatible_match_rows",
    "hla_compatible_templates",
    "hla_compatible_beta_groups",
    "hla_compatible_epitopes",
    "viral_neighbor_match_rows",
    "viral_neighbor_templates",
    "viral_neighbor_beta_groups",
    "viral_neighbor_epitopes",
    "exact_viral_reuse_match_rows",
    "exact_viral_reuse_templates",
    "exact_viral_reuse_beta_groups",
    "exact_viral_reuse_epitopes",
    "boltz_modeled_viral_neighbor_beta_groups",
    "rarefied_beta_groups",
    "rarefied_viral_neighbor_beta_groups",
    "viral_neighbor_rows_per_million",
    "viral_neighbor_template_fraction",
)

DENG_SPECIFICITY_COHORT_COLUMNS = (
    "cohort_status",
    "input_material",
    "sample_count",
    "positive_sample_count",
    "median_productive_beta_rows",
    "median_hla_compatible_match_rows",
    "median_viral_neighbor_beta_groups",
    "median_viral_neighbor_epitopes",
    "median_rarefied_viral_neighbor_beta_groups",
    "median_viral_neighbor_rows_per_million",
)

DENG_SPECIFICITY_STATUS_MODEL_COLUMNS = (
    "endpoint",
    "contrast",
    "first_status",
    "second_status",
    "first_sample_count",
    "second_sample_count",
    "material_count",
    "first_material_adjusted_mean",
    "second_material_adjusted_mean",
    "observed_material_adjusted_diff",
    "permuted_mean",
    "permuted_sd",
    "permutation_abs_ge_count",
    "permutation_count",
    "p_value_two_sided",
)

DENG_SPECIFICITY_DIVERSITY_COLUMNS = (
    "sample_id",
    "cohort_status",
    "input_material",
    "productive_beta_rows",
    "productive_templates",
    "rarefaction_depth",
    "viral_neighbor_signal_sum",
    "viral_neighbor_positive_beta_groups",
    "viral_neighbor_profile_shannon",
    "viral_neighbor_profile_effective_beta_groups",
    "viral_neighbor_profile_gini_simpson",
    "viral_neighbor_profile_evenness",
    "viral_neighbor_top_beta_group_share",
)

DENG_SPECIFICITY_DIVERSITY_STATUS_MODEL_COLUMNS = DENG_SPECIFICITY_STATUS_MODEL_COLUMNS

DENG_SPECIFICITY_PROFILE_CLUSTER_COLUMNS = (
    "sample_id",
    "cohort_status",
    "input_material",
    "productive_beta_rows",
    "productive_templates",
    "rarefaction_depth",
    "profile_cluster",
    "cluster_label",
    "viral_neighbor_signal_sum",
    "viral_neighbor_positive_beta_groups",
    "viral_neighbor_profile_effective_beta_groups",
    "viral_neighbor_profile_evenness",
    "viral_neighbor_top_beta_group_share",
    "dominant_beta_group_id",
    "dominant_epitope_id",
    "dominant_hla",
    "dominant_signal",
    "dominant_signal_share",
)

DENG_SPECIFICITY_PROFILE_CLUSTER_SUMMARY_COLUMNS = (
    "profile_cluster",
    "cluster_label",
    "sample_count",
    "positive_sample_count",
    "control_sample_count",
    "previvor_sample_count",
    "survivor_sample_count",
    "blood_sample_count",
    "pbmc_sample_count",
    "median_signal_sum",
    "median_effective_beta_groups",
    "median_top_beta_group_share",
    "top_dominant_epitope_id",
)

DENG_SPECIFICITY_EPITOPE_STATUS_MODEL_COLUMNS = (
    "epitope_id",
    "hla",
    *DENG_SPECIFICITY_STATUS_MODEL_COLUMNS,
)

DENG_SPECIFICITY_BETA_GROUP_STATUS_DRIVER_COLUMNS = (
    "beta_group_id",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "contrast",
    "first_status",
    "second_status",
    "first_sample_count",
    "second_sample_count",
    "material_count",
    "first_positive_sample_count",
    "second_positive_sample_count",
    "first_match_rows",
    "second_match_rows",
    "first_material_adjusted_mean",
    "second_material_adjusted_mean",
    "observed_material_adjusted_diff",
    "abs_observed_material_adjusted_diff",
)

DENG_STRUCTURE_PRIORITY_COLUMNS = (
    "structure_priority_rank",
    "structure_priority_score",
    "priority_tier",
    "ready_for_new_boltz",
    "already_boltz_modeled",
    "priority_reason",
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "epitope_id",
    "hla",
    "viral_antigen_species",
    "viral_epitope",
    "viral_source_record",
    "ls_cdr3a",
    "ls_trav",
    "ls_traj",
    "cdr3b",
    "trbv",
    "trbj",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "best_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "best_peptide_edit_similarity",
    "exact_cdr3b_reuse",
    "paired_alpha_available",
    "structure_ready",
    "likely_public_cmv",
    "beta_group_id",
    "hla_compatible_match_rows",
    "viral_neighbor_match_rows",
    "exact_viral_reuse_match_rows",
    "sample_count",
    "blood_sample_count",
    "pbmc_sample_count",
    "control_sample_count",
    "previvor_sample_count",
    "survivor_sample_count",
    "templates",
)

DENG_BETA_DRIVER_STRUCTURE_QUEUE_COLUMNS = (
    "driver_structure_rank",
    "driver_abs_adjusted_diff",
    "driver_observed_material_adjusted_diff",
    "driver_contrast",
    "driver_first_positive_sample_count",
    "driver_second_positive_sample_count",
    "driver_first_match_rows",
    "driver_second_match_rows",
    "ready_for_new_boltz",
    "already_boltz_modeled",
    "priority_tier",
    "candidate_id",
    "structure_priority_rank",
    "structure_priority_score",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "beta_group_id",
    "viral_antigen_species",
    "viral_epitope",
    "viral_source_record",
    "paired_alpha_available",
    "structure_ready",
    "likely_public_cmv",
    "exact_cdr3b_reuse",
    "sample_count",
)

DENG_BETA_DRIVER_ALPHA_RESCUE_QUEUE_COLUMNS = (
    "alpha_rescue_rank",
    "candidate_id",
    "sequence_target_id",
    "sequence_name",
    "fill_status",
    "missing_lookup_fields",
    "driver_structure_rank",
    "driver_abs_adjusted_diff",
    "driver_observed_material_adjusted_diff",
    "driver_contrast",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "viral_antigen_species",
    "viral_epitope",
    "viral_source_record",
    "sample_count",
)

DENG_BETA_DRIVER_ALPHA_SOURCE_AUDIT_COLUMNS = (
    "alpha_rescue_rank",
    "candidate_id",
    "sequence_target_id",
    "viral_source_record",
    "viral_reference",
    "viral_epitope",
    "viral_antigen_species",
    "source_epitope_records",
    "source_epitope_paired_alpha_records",
    "source_epitope_unique_paired_alphas",
    "same_beta_records",
    "same_beta_paired_alpha_records",
    "exact_record_has_paired_alpha",
    "rescue_status",
)

IMMUNOSEQ_USECOLS = (
    "sample_name",
    "amino_acid",
    "v_gene",
    "j_gene",
    "templates",
    "seq_reads",
    "frequency",
    "productive_frequency",
    "frame_type",
)


def build_zenodo_file_manifest(record: dict) -> pd.DataFrame:
    """Build a compact Zenodo file manifest from one record API payload."""
    rows = []
    for file_record in record.get("files", []):
        checksum_kind, checksum = _split_checksum(str(file_record["checksum"]))
        rows.append(
            {
                "record_id": str(record["id"]),
                "doi": record.get("doi", ""),
                "title": record.get("title", ""),
                "file_key": file_record["key"],
                "size_bytes": int(file_record["size"]),
                "checksum_md5": checksum if checksum_kind == "md5" else "",
                "url": file_record["links"]["self"],
                "license": record.get("metadata", {}).get("license", {}).get("id", ""),
            }
        )

    return pd.DataFrame(rows, columns=DENG_ZENODO_COLUMNS)


def download_archive(
    url: str,
    output_path: Path,
    checksum_md5: str = "",
    chunk_size: int = 1024 * 1024,
    timeout: float = 30.0,
) -> None:
    """Download a Zenodo archive and optionally validate its MD5 checksum."""
    if output_path.exists() and _valid_md5(output_path, checksum_md5):
        return

    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = output_path.with_suffix(output_path.suffix + ".tmp")

    with requests.get(
        url,
        headers={"User-Agent": "tcr-mimicry-benchmark/0.1"},
        stream=True,
        timeout=timeout,
    ) as response:
        response.raise_for_status()
        with temporary_path.open("wb") as handle:
            for chunk in response.iter_content(chunk_size=chunk_size):
                if chunk:
                    handle.write(chunk)

    if checksum_md5 and not _valid_md5(temporary_path, checksum_md5):
        temporary_path.unlink(missing_ok=True)
        raise ValueError(f"{output_path.name} failed MD5 validation")

    temporary_path.replace(output_path)


def build_archive_file_inventory(archive_path: Path) -> pd.DataFrame:
    """Inspect the Deng/Vilar archive and list sample TSV members."""
    rows = []
    with zipfile.ZipFile(archive_path) as archive:
        for info in archive.infolist():
            parsed = parse_archive_member(info.filename)
            if parsed is None:
                continue
            rows.append(
                {
                    **parsed,
                    "archive_member": info.filename,
                    "compressed_size_bytes": int(info.compress_size),
                    "uncompressed_size_bytes": int(info.file_size),
                    "compression_method": int(info.compress_type),
                }
            )

    return pd.DataFrame(rows, columns=DENG_ARCHIVE_FILE_COLUMNS).sort_values(
        ["sample_prefix", "sample_id"], ignore_index=True
    )


def build_sample_inventory(archive_files: pd.DataFrame) -> pd.DataFrame:
    """Build one Deng/Vilar row per archived TCRseq sample."""
    if archive_files.empty:
        return pd.DataFrame(columns=DENG_SAMPLE_COLUMNS)

    return (
        archive_files.loc[:, DENG_SAMPLE_COLUMNS]
        .sort_values(["sample_prefix", "sample_id"])
        .reset_index(drop=True)
    )


def read_deng_sample_metadata_workbook(workbook_path: Path) -> pd.DataFrame:
    """Read the Deng/Vilar Supplementary Data 12 sample workbook."""
    return pd.read_excel(
        workbook_path,
        sheet_name=DENG_SAMPLE_METADATA_SHEET,
        header=2,
    )


def normalize_deng_sample_metadata(table: pd.DataFrame) -> pd.DataFrame:
    """Normalize Deng/Vilar PBMC and whole-blood sample metadata."""
    if table.empty:
        return pd.DataFrame(columns=DENG_SAMPLE_METADATA_COLUMNS)

    data = table.rename(columns=_DENG_SAMPLE_METADATA_COLUMN_MAP)
    normalized = pd.DataFrame(index=data.index)
    for column in DENG_SAMPLE_METADATA_COLUMNS:
        if column == "sample_prefix":
            continue
        normalized[column] = data.get(column, "")

    for column in normalized.columns:
        if column != "age":
            normalized[column] = normalized[column].map(_text)

    normalized = normalized.loc[normalized["sample_id"].ne("")]
    normalized["sample_prefix"] = (
        normalized["sample_id"]
        .str.extract(
            r"^([A-Z]+)_",
            expand=False,
        )
        .fillna("")
    )
    normalized["cohort_status"] = normalized["cohort_status"].str.strip()
    normalized["input_material"] = normalized["input_material"].str.strip()
    normalized["age"] = pd.to_numeric(
        normalized["age"],
        errors="coerce",
    ).astype("Int64")

    return (
        normalized.loc[:, DENG_SAMPLE_METADATA_COLUMNS]
        .drop_duplicates("sample_id")
        .sort_values(["sample_prefix", "sample_id"])
        .reset_index(drop=True)
    )


def normalize_immunoseq_beta_table(sample_id: str, table: pd.DataFrame) -> pd.DataFrame:
    """Normalize one Adaptive immunoSEQ TCRB export to compact productive betas."""
    if table.empty:
        return pd.DataFrame(columns=DENG_TCR_BETA_COLUMNS)

    rows = []
    for row in table.to_dict("records"):
        cdr3b = _text(row.get("amino_acid"))
        if not cdr3b or _text(row.get("frame_type")).lower() != "in":
            continue

        rows.append(
            {
                "sample_id": sample_id,
                "cdr3b": normalize_cdr3(cdr3b),
                "trbv": normalize_adaptive_tcr_gene(_text(row.get("v_gene"))),
                "trbj": normalize_adaptive_tcr_gene(_text(row.get("j_gene"))),
                "templates": _int(row.get("templates")),
                "seq_reads": _int(row.get("seq_reads")),
                "frequency": _float(row.get("frequency")),
                "productive_frequency": _float(row.get("productive_frequency")),
            }
        )

    return pd.DataFrame(rows, columns=DENG_TCR_BETA_COLUMNS)


def normalize_archive_member(
    archive: zipfile.ZipFile,
    archive_member: str,
) -> pd.DataFrame:
    """Read and normalize one sample TSV member from the ZIP archive."""
    parsed = parse_archive_member(archive_member)
    if parsed is None:
        raise ValueError(f"Not a Deng/Vilar sample TSV member: {archive_member}")

    with archive.open(archive_member) as handle:
        table = pd.read_csv(
            handle,
            sep="\t",
            usecols=lambda column: column in IMMUNOSEQ_USECOLS,
        )

    return normalize_immunoseq_beta_table(parsed["sample_id"], table)


def build_deng_beta_atlas(beta_groups: pd.DataFrame) -> pd.DataFrame:
    """Build exact CDR3-beta/V/J keys from recurrent LS beta groups."""
    if beta_groups.empty:
        return pd.DataFrame(columns=DENG_BETA_ATLAS_COLUMNS)

    atlas = beta_groups.loc[:, DENG_BETA_ATLAS_COLUMNS].copy()
    for column in ("beta_group_id", "epitope_id", "hla"):
        atlas[column] = atlas[column].map(_text)
    _normalize_beta_keys(atlas)
    for column in ("has_viral_neighbor", "has_exact_viral_cdr3b_reuse"):
        atlas[column] = atlas[column].map(_bool)

    atlas = atlas.loc[
        atlas["beta_group_id"].ne("") & atlas.loc[:, DENG_BETA_MATCH_KEY_COLUMNS].ne("").all(axis=1)
    ]

    return (
        atlas.drop_duplicates()
        .sort_values(["cdr3b", "trbv", "trbj", "epitope_id", "hla"])
        .reset_index(drop=True)
    )


def build_deng_vdjdb_viral_beta_reference(viral_tcrs: pd.DataFrame) -> pd.DataFrame:
    """Build exact public viral CDR3-beta/V/J keys from normalized VDJdb rows."""
    if viral_tcrs.empty:
        return pd.DataFrame(columns=DENG_VDJDB_VIRAL_BETA_COLUMNS)

    reference = viral_tcrs.loc[:, DENG_BETA_MATCH_KEY_COLUMNS].copy()
    _normalize_beta_keys(reference)
    reference = reference.loc[reference.loc[:, DENG_BETA_MATCH_KEY_COLUMNS].ne("").all(axis=1)]

    return (
        reference.drop_duplicates()
        .sort_values(list(DENG_BETA_MATCH_KEY_COLUMNS))
        .reset_index(drop=True)
    )


def build_deng_beta_atlas_sample_burden(
    deng_betas: pd.DataFrame | Iterable[pd.DataFrame],
    samples: pd.DataFrame,
    beta_atlas: pd.DataFrame,
    viral_beta_reference: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Score Deng/Vilar beta rows against LS and public-viral exact V/J keys."""
    chunks = [deng_betas] if isinstance(deng_betas, pd.DataFrame) else deng_betas
    scored: pd.DataFrame | None = None
    for chunk in chunks:
        if chunk.empty:
            continue
        partial = _score_deng_beta_chunk(chunk, beta_atlas, viral_beta_reference)
        if scored is None:
            scored = partial
        else:
            scored = _combine_deng_beta_scores(scored, partial)

    if scored is None:
        scored = pd.DataFrame(columns=("sample_id", *_DENG_BETA_ATLAS_COUNT_COLUMNS))

    base = _sample_base(samples, scored)
    burden = base.merge(scored, on="sample_id", how="left")
    for column in _DENG_BETA_ATLAS_COUNT_COLUMNS:
        burden[column] = pd.to_numeric(burden[column], errors="coerce").fillna(0)

    _add_fraction(
        burden,
        "recurrent_ls_beta_rows",
        "productive_beta_rows",
        "recurrent_ls_beta_rows_per_million",
        scale=1_000_000.0,
    )
    _add_fraction(
        burden,
        "recurrent_ls_beta_templates",
        "productive_templates",
        "recurrent_ls_beta_template_fraction",
    )
    _add_fraction(
        burden,
        "viral_neighbor_ls_beta_rows",
        "productive_beta_rows",
        "viral_neighbor_ls_beta_rows_per_million",
        scale=1_000_000.0,
    )
    _add_fraction(
        burden,
        "viral_neighbor_ls_beta_templates",
        "productive_templates",
        "viral_neighbor_ls_beta_template_fraction",
    )
    _add_fraction(
        burden,
        "exact_viral_reuse_ls_beta_rows",
        "productive_beta_rows",
        "exact_viral_reuse_ls_beta_rows_per_million",
        scale=1_000_000.0,
    )
    _add_fraction(
        burden,
        "exact_viral_reuse_ls_beta_templates",
        "productive_templates",
        "exact_viral_reuse_ls_beta_template_fraction",
    )
    _add_fraction(
        burden,
        "vdjdb_viral_beta_rows",
        "productive_beta_rows",
        "vdjdb_viral_beta_rows_per_million",
        scale=1_000_000.0,
    )
    _add_fraction(
        burden,
        "vdjdb_viral_beta_templates",
        "productive_templates",
        "vdjdb_viral_beta_template_fraction",
    )

    for column in _DENG_BETA_ATLAS_INTEGER_COLUMNS:
        burden[column] = burden[column].astype(int)

    return (
        burden.sort_values(["sample_prefix", "sample_id"])
        .loc[:, DENG_BETA_ATLAS_SAMPLE_BURDEN_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_beta_atlas_hla_compatible_burden(
    deng_betas: pd.DataFrame | Iterable[pd.DataFrame],
    samples: pd.DataFrame,
    metadata: pd.DataFrame,
    beta_atlas: pd.DataFrame,
    viral_beta_reference: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Score Deng/Vilar beta rows against LS keys and donor HLA-A/B alleles."""
    donor_hlas = _donor_class_i_hlas_by_sample(metadata)
    match_metadata = _deng_hla_match_metadata(metadata)
    chunks = [deng_betas] if isinstance(deng_betas, pd.DataFrame) else deng_betas
    scored: pd.DataFrame | None = None
    matches = []
    count_columns = (
        *_DENG_BETA_ATLAS_COUNT_COLUMNS,
        *_DENG_BETA_ATLAS_HLA_COMPATIBLE_COUNT_COLUMNS,
    )

    for chunk in chunks:
        if chunk.empty:
            continue

        normalized = _normalize_deng_beta_chunk(chunk)
        atlas_matches = _match_deng_beta_atlas(normalized, beta_atlas)
        _add_donor_hla_compatibility(atlas_matches, donor_hlas)

        partial = _score_deng_beta_normalized_chunk(
            normalized,
            atlas_matches,
            viral_beta_reference,
        )
        _add_atlas_match_counts(
            partial,
            atlas_matches.loc[atlas_matches["donor_has_hla"].map(_bool)],
            "hla_compatible_recurrent_ls",
        )
        _add_atlas_match_counts(
            partial,
            atlas_matches.loc[
                atlas_matches["donor_has_hla"].map(_bool)
                & atlas_matches["has_viral_neighbor"].map(_bool)
            ],
            "hla_compatible_viral_neighbor_ls",
        )
        _add_atlas_match_counts(
            partial,
            atlas_matches.loc[
                atlas_matches["donor_has_hla"].map(_bool)
                & atlas_matches["has_exact_viral_cdr3b_reuse"].map(_bool)
            ],
            "hla_compatible_exact_viral_reuse_ls",
        )

        for column in _DENG_BETA_ATLAS_HLA_COMPATIBLE_COUNT_COLUMNS:
            if column not in partial:
                partial[column] = 0

        if not atlas_matches.empty:
            matches.append(_format_deng_hla_match_rows(atlas_matches, match_metadata))

        if scored is None:
            scored = partial.loc[:, ["sample_id", *count_columns]]
        else:
            scored = _combine_deng_beta_scores(
                scored,
                partial,
                count_columns=count_columns,
            )

    if scored is None:
        scored = pd.DataFrame(columns=("sample_id", *count_columns))

    base = _sample_base(samples, scored)
    burden = base.merge(scored, on="sample_id", how="left")
    for column in count_columns:
        burden[column] = pd.to_numeric(burden[column], errors="coerce").fillna(0)

    _add_beta_atlas_sample_fractions(burden)
    _add_hla_compatible_sample_fractions(burden)

    for column in (
        *_DENG_BETA_ATLAS_INTEGER_COLUMNS,
        *_DENG_BETA_ATLAS_HLA_COMPATIBLE_COUNT_COLUMNS,
    ):
        burden[column] = burden[column].astype(int)

    burden = _annotate_hla_compatible_burden(burden, metadata)

    if matches:
        match_table = pd.concat(matches, ignore_index=True)
    else:
        match_table = pd.DataFrame(columns=DENG_BETA_ATLAS_HLA_MATCH_COLUMNS)

    return (
        burden.sort_values(["sample_prefix", "sample_id"])
        .loc[:, DENG_BETA_ATLAS_HLA_COMPATIBLE_BURDEN_COLUMNS]
        .reset_index(drop=True),
        match_table.sort_values(
            ["sample_id", "donor_has_hla", "hla", "epitope_id"],
            ascending=[True, False, True, True],
        )
        .loc[:, DENG_BETA_ATLAS_HLA_MATCH_COLUMNS]
        .reset_index(drop=True),
    )


def annotate_deng_beta_atlas_sample_burden(
    burden: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    """Attach true Deng/Vilar cohort metadata to exact beta-burden rows."""
    if burden.empty:
        return pd.DataFrame(columns=DENG_BETA_ATLAS_COHORT_BURDEN_COLUMNS)

    metadata = metadata.loc[:, DENG_SAMPLE_METADATA_COLUMNS].drop_duplicates("sample_id")
    annotated = burden.merge(
        metadata.drop(columns="sample_prefix"),
        on="sample_id",
        how="left",
        validate="one_to_one",
    )

    for column in DENG_BETA_ATLAS_COHORT_BURDEN_COLUMNS:
        if column not in annotated:
            annotated[column] = ""
        if column != "age":
            annotated[column] = annotated[column].fillna("")

    annotated["age"] = pd.to_numeric(
        annotated["age"],
        errors="coerce",
    ).astype("Int64")

    return annotated.loc[:, DENG_BETA_ATLAS_COHORT_BURDEN_COLUMNS]


def build_deng_beta_atlas_cohort_summary(
    annotated_burden: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize Deng/Vilar LS beta-burden rows by true cohort and material."""
    if annotated_burden.empty:
        return pd.DataFrame(columns=DENG_BETA_ATLAS_COHORT_SUMMARY_COLUMNS)

    data = annotated_burden.copy()
    data["cohort_status"] = data["cohort_status"].map(_text)
    data["input_material"] = data["input_material"].map(_text)
    data = data.loc[data["cohort_status"].ne("") & data["input_material"].ne("")].copy()
    if data.empty:
        return pd.DataFrame(columns=DENG_BETA_ATLAS_COHORT_SUMMARY_COLUMNS)

    for column in (
        "recurrent_ls_beta_rows",
        "viral_neighbor_ls_beta_rows",
        "exact_viral_reuse_ls_beta_rows",
        "recurrent_ls_beta_rows_per_million",
        "viral_neighbor_ls_beta_rows_per_million",
        "exact_viral_reuse_ls_beta_rows_per_million",
        "vdjdb_viral_beta_rows_per_million",
    ):
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0)

    grouped = data.groupby(["cohort_status", "input_material"], sort=True)
    summary = grouped.agg(
        sample_count=("sample_id", "nunique"),
        recurrent_ls_positive_samples=(
            "recurrent_ls_beta_rows",
            _positive_count,
        ),
        viral_neighbor_ls_positive_samples=(
            "viral_neighbor_ls_beta_rows",
            _positive_count,
        ),
        exact_viral_reuse_ls_positive_samples=(
            "exact_viral_reuse_ls_beta_rows",
            _positive_count,
        ),
        recurrent_ls_beta_rows=("recurrent_ls_beta_rows", "sum"),
        viral_neighbor_ls_beta_rows=("viral_neighbor_ls_beta_rows", "sum"),
        exact_viral_reuse_ls_beta_rows=(
            "exact_viral_reuse_ls_beta_rows",
            "sum",
        ),
        recurrent_ls_beta_rows_per_million_median=(
            "recurrent_ls_beta_rows_per_million",
            "median",
        ),
        viral_neighbor_ls_beta_rows_per_million_median=(
            "viral_neighbor_ls_beta_rows_per_million",
            "median",
        ),
        exact_viral_reuse_ls_beta_rows_per_million_median=(
            "exact_viral_reuse_ls_beta_rows_per_million",
            "median",
        ),
        vdjdb_viral_beta_rows_per_million_median=(
            "vdjdb_viral_beta_rows_per_million",
            "median",
        ),
    )

    return (
        summary.reset_index()
        .assign(
            _status_order=lambda df: df["cohort_status"].map(_DENG_STATUS_ORDER),
            _material_order=lambda df: df["input_material"].map(_DENG_MATERIAL_ORDER),
        )
        .sort_values(["_status_order", "_material_order", "cohort_status"])
        .loc[:, DENG_BETA_ATLAS_COHORT_SUMMARY_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_beta_atlas_hla_compatible_cohort_summary(
    annotated_burden: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize Deng/Vilar HLA-compatible LS beta burden by cohort."""
    if annotated_burden.empty:
        return pd.DataFrame(columns=DENG_BETA_ATLAS_HLA_COMPATIBLE_COHORT_SUMMARY_COLUMNS)

    data = annotated_burden.copy()
    data["cohort_status"] = data["cohort_status"].map(_text)
    data["input_material"] = data["input_material"].map(_text)
    data = data.loc[data["cohort_status"].ne("") & data["input_material"].ne("")].copy()
    if data.empty:
        return pd.DataFrame(columns=DENG_BETA_ATLAS_HLA_COMPATIBLE_COHORT_SUMMARY_COLUMNS)

    for column in _DENG_BETA_ATLAS_COHORT_NUMERIC_COLUMNS:
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0)

    grouped = data.groupby(["cohort_status", "input_material"], sort=True)
    summary = grouped.agg(
        sample_count=("sample_id", "nunique"),
        recurrent_ls_positive_samples=(
            "recurrent_ls_beta_rows",
            _positive_count,
        ),
        viral_neighbor_ls_positive_samples=(
            "viral_neighbor_ls_beta_rows",
            _positive_count,
        ),
        exact_viral_reuse_ls_positive_samples=(
            "exact_viral_reuse_ls_beta_rows",
            _positive_count,
        ),
        recurrent_ls_beta_rows=("recurrent_ls_beta_rows", "sum"),
        viral_neighbor_ls_beta_rows=("viral_neighbor_ls_beta_rows", "sum"),
        exact_viral_reuse_ls_beta_rows=(
            "exact_viral_reuse_ls_beta_rows",
            "sum",
        ),
        recurrent_ls_beta_rows_per_million_median=(
            "recurrent_ls_beta_rows_per_million",
            "median",
        ),
        viral_neighbor_ls_beta_rows_per_million_median=(
            "viral_neighbor_ls_beta_rows_per_million",
            "median",
        ),
        exact_viral_reuse_ls_beta_rows_per_million_median=(
            "exact_viral_reuse_ls_beta_rows_per_million",
            "median",
        ),
        vdjdb_viral_beta_rows_per_million_median=(
            "vdjdb_viral_beta_rows_per_million",
            "median",
        ),
        hla_compatible_recurrent_ls_positive_samples=(
            "hla_compatible_recurrent_ls_beta_rows",
            _positive_count,
        ),
        hla_compatible_viral_neighbor_ls_positive_samples=(
            "hla_compatible_viral_neighbor_ls_beta_rows",
            _positive_count,
        ),
        hla_compatible_exact_viral_reuse_ls_positive_samples=(
            "hla_compatible_exact_viral_reuse_ls_beta_rows",
            _positive_count,
        ),
        hla_compatible_recurrent_ls_beta_rows=(
            "hla_compatible_recurrent_ls_beta_rows",
            "sum",
        ),
        hla_compatible_viral_neighbor_ls_beta_rows=(
            "hla_compatible_viral_neighbor_ls_beta_rows",
            "sum",
        ),
        hla_compatible_exact_viral_reuse_ls_beta_rows=(
            "hla_compatible_exact_viral_reuse_ls_beta_rows",
            "sum",
        ),
        hla_compatible_recurrent_ls_beta_rows_per_million_median=(
            "hla_compatible_recurrent_ls_beta_rows_per_million",
            "median",
        ),
        hla_compatible_viral_neighbor_ls_beta_rows_per_million_median=(
            "hla_compatible_viral_neighbor_ls_beta_rows_per_million",
            "median",
        ),
        hla_compatible_exact_viral_reuse_ls_beta_rows_per_million_median=(
            "hla_compatible_exact_viral_reuse_ls_beta_rows_per_million",
            "median",
        ),
    )

    return (
        summary.reset_index()
        .assign(
            _status_order=lambda df: df["cohort_status"].map(_DENG_STATUS_ORDER),
            _material_order=lambda df: df["input_material"].map(_DENG_MATERIAL_ORDER),
        )
        .sort_values(["_status_order", "_material_order", "cohort_status"])
        .loc[:, DENG_BETA_ATLAS_HLA_COMPATIBLE_COHORT_SUMMARY_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_beta_atlas_hla_epitope_summary(
    matches: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize donor-HLA-compatible exact LS beta hits by epitope."""
    data = _compatible_hla_matches(matches)
    if data.empty:
        return pd.DataFrame(columns=DENG_BETA_ATLAS_HLA_EPITOPE_SUMMARY_COLUMNS)

    data = _prepare_hla_match_summary_rows(data)
    grouped = data.groupby(["epitope_id", "hla"], dropna=False, sort=True)
    summary = grouped.agg(
        hla_compatible_match_rows=("sample_id", "size"),
        viral_neighbor_match_rows=("has_viral_neighbor", "sum"),
        exact_viral_reuse_match_rows=("has_exact_viral_cdr3b_reuse", "sum"),
        templates=("templates", "sum"),
        beta_group_count=("beta_group_id", "nunique"),
        sample_count=("sample_id", "nunique"),
        blood_sample_count=("blood_sample_id", "nunique"),
        pbmc_sample_count=("pbmc_sample_id", "nunique"),
        control_sample_count=("control_sample_id", "nunique"),
        previvor_sample_count=("previvor_sample_id", "nunique"),
        survivor_sample_count=("survivor_sample_id", "nunique"),
    )

    total_match_rows = max(1, int(data.shape[0]))
    total_viral_rows = max(1, int(data["has_viral_neighbor"].sum()))
    return (
        summary.reset_index()
        .assign(
            match_row_fraction=lambda df: df["hla_compatible_match_rows"] / total_match_rows,
            viral_neighbor_match_row_fraction=lambda df: (
                df["viral_neighbor_match_rows"] / total_viral_rows
            ),
        )
        .sort_values(
            [
                "viral_neighbor_match_rows",
                "hla_compatible_match_rows",
                "sample_count",
                "epitope_id",
            ],
            ascending=[False, False, False, True],
        )
        .loc[:, DENG_BETA_ATLAS_HLA_EPITOPE_SUMMARY_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_beta_atlas_hla_cohort_epitope_summary(
    matches: pd.DataFrame,
    burden: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize donor-HLA-compatible LS beta hits by epitope and cohort."""
    data = _prepare_hla_match_summary_rows(_compatible_hla_matches(matches))
    denominators = _deng_cohort_material_sample_counts(burden)
    if data.empty:
        return pd.DataFrame(columns=DENG_BETA_ATLAS_HLA_COHORT_EPITOPE_COLUMNS)

    grouped = data.groupby(
        ["epitope_id", "hla", "cohort_status", "input_material"],
        dropna=False,
        sort=True,
    )
    summary = grouped.agg(
        positive_sample_count=("sample_id", "nunique"),
        hla_compatible_match_rows=("sample_id", "size"),
        viral_neighbor_match_rows=("has_viral_neighbor", "sum"),
        exact_viral_reuse_match_rows=("has_exact_viral_cdr3b_reuse", "sum"),
        templates=("templates", "sum"),
    ).reset_index()
    summary = summary.merge(
        denominators,
        on=["cohort_status", "input_material"],
        how="left",
        validate="many_to_one",
    )
    summary["cohort_sample_count"] = (
        pd.to_numeric(summary["cohort_sample_count"], errors="coerce").fillna(0).astype(int)
    )
    _add_fraction(
        summary,
        "positive_sample_count",
        "cohort_sample_count",
        "positive_sample_fraction",
    )

    return (
        summary.assign(
            _status_order=lambda df: df["cohort_status"].map(_DENG_STATUS_ORDER),
            _material_order=lambda df: df["input_material"].map(_DENG_MATERIAL_ORDER),
        )
        .sort_values(
            [
                "epitope_id",
                "hla",
                "_status_order",
                "_material_order",
                "cohort_status",
                "input_material",
            ]
        )
        .loc[:, DENG_BETA_ATLAS_HLA_COHORT_EPITOPE_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_beta_atlas_hla_beta_group_summary(
    matches: pd.DataFrame,
    beta_groups: pd.DataFrame,
    candidate_shortlist: pd.DataFrame | None = None,
    boltz_run_summary: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Summarize donor-HLA-compatible Deng/Vilar hits by LS beta group."""
    data = _prepare_hla_match_summary_rows(_compatible_hla_matches(matches))
    if data.empty:
        return pd.DataFrame(columns=DENG_BETA_ATLAS_HLA_BETA_GROUP_COLUMNS)

    grouped = data.groupby(
        ["beta_group_id", "epitope_id", "hla", "cdr3b", "trbv", "trbj"],
        dropna=False,
        sort=True,
    )
    summary = grouped.agg(
        hla_compatible_match_rows=("sample_id", "size"),
        viral_neighbor_match_rows=("has_viral_neighbor", "sum"),
        exact_viral_reuse_match_rows=("has_exact_viral_cdr3b_reuse", "sum"),
        templates=("templates", "sum"),
        sample_count=("sample_id", "nunique"),
        blood_sample_count=("blood_sample_id", "nunique"),
        pbmc_sample_count=("pbmc_sample_id", "nunique"),
        control_sample_count=("control_sample_id", "nunique"),
        previvor_sample_count=("previvor_sample_id", "nunique"),
        survivor_sample_count=("survivor_sample_id", "nunique"),
    ).reset_index()

    summary = summary.merge(
        _deng_beta_group_annotations(beta_groups),
        on="beta_group_id",
        how="left",
        validate="many_to_one",
    ).merge(
        _deng_beta_group_model_tags(candidate_shortlist, boltz_run_summary),
        on=["epitope_id", "hla", "cdr3b", "trbv", "trbj"],
        how="left",
        validate="many_to_one",
    )

    for column in (
        "has_viral_neighbor",
        "has_exact_viral_cdr3b_reuse",
    ):
        summary[column] = summary[column].map(_bool)
    for column in (
        "exact_viral_cdr3b_reuse_count",
        "viral_neighbor_count",
        "unique_viral_species",
        "structure_ready_candidate_count",
        "boltz_succeeded_candidate_count",
    ):
        summary[column] = (
            pd.to_numeric(
                summary[column],
                errors="coerce",
            )
            .fillna(0)
            .astype(int)
        )
    for column in (
        "nearest_cdr3b_edit_distance",
        "best_cdr3b_edit_similarity",
        "best_peptide_edit_similarity",
    ):
        summary[column] = pd.to_numeric(summary[column], errors="coerce")
    for column in ("best_viral_antigen_species", "best_viral_epitope"):
        summary[column] = summary[column].fillna("").map(_text)
    summary["modeled_viral_species"] = summary["modeled_viral_species"].fillna("")

    return (
        summary.sort_values(
            [
                "viral_neighbor_match_rows",
                "hla_compatible_match_rows",
                "sample_count",
                "templates",
                "beta_group_id",
            ],
            ascending=[False, False, False, False, True],
        )
        .loc[:, DENG_BETA_ATLAS_HLA_BETA_GROUP_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_specificity_profile_matrix(
    matches: pd.DataFrame,
    burden: pd.DataFrame,
    beta_group_summary: pd.DataFrame,
    rarefaction_depth: int = 8_000,
) -> pd.DataFrame:
    """Build a sample-by-LS-beta-group matrix for Deng/Vilar exact matches."""
    if burden.empty or beta_group_summary.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_PROFILE_COLUMNS)

    samples = _deng_specificity_samples(burden)
    beta_groups = _deng_specificity_beta_groups(beta_group_summary)
    if samples.empty or beta_groups.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_PROFILE_COLUMNS)

    matrix = samples.merge(beta_groups, how="cross")
    donor_hlas = _donor_class_i_hlas_by_sample(samples)
    _add_donor_hla_compatibility(matrix, donor_hlas)

    hit_counts = _deng_specificity_hit_counts(matches)
    matrix = matrix.merge(
        hit_counts,
        on=["sample_id", "beta_group_id"],
        how="left",
        validate="one_to_one",
    )
    for column in ("hla_compatible_match_rows", "hla_compatible_templates"):
        matrix[column] = pd.to_numeric(matrix[column], errors="coerce").fillna(0)

    matrix["rarefaction_depth"] = int(rarefaction_depth)
    matrix["has_viral_neighbor"] = matrix["has_viral_neighbor"].map(_bool)
    matrix["has_exact_viral_cdr3b_reuse"] = matrix["has_exact_viral_cdr3b_reuse"].map(_bool)
    matrix["has_boltz_model"] = (
        pd.to_numeric(
            matrix["boltz_succeeded_candidate_count"],
            errors="coerce",
        )
        .fillna(0)
        .gt(0)
    )

    matrix.loc[~matrix["donor_has_hla"].map(_bool), "hla_compatible_match_rows"] = 0
    matrix.loc[~matrix["donor_has_hla"].map(_bool), "hla_compatible_templates"] = 0
    matrix["viral_neighbor_match_rows"] = matrix["hla_compatible_match_rows"].where(
        matrix["has_viral_neighbor"],
        0,
    )
    matrix["viral_neighbor_templates"] = matrix["hla_compatible_templates"].where(
        matrix["has_viral_neighbor"],
        0,
    )
    matrix["exact_viral_reuse_match_rows"] = matrix["hla_compatible_match_rows"].where(
        matrix["has_exact_viral_cdr3b_reuse"], 0
    )
    matrix["exact_viral_reuse_templates"] = matrix["hla_compatible_templates"].where(
        matrix["has_exact_viral_cdr3b_reuse"], 0
    )
    matrix["boltz_modeled_viral_neighbor_match_rows"] = matrix["hla_compatible_match_rows"].where(
        matrix["has_viral_neighbor"] & matrix["has_boltz_model"], 0
    )

    matrix["rarefied_match_probability"] = [
        _rarefied_hit_probability(total, hits, rarefaction_depth)
        for total, hits in zip(
            matrix["productive_beta_rows"],
            matrix["hla_compatible_match_rows"],
        )
    ]
    matrix["rarefied_viral_neighbor_match_probability"] = matrix[
        "rarefied_match_probability"
    ].where(matrix["has_viral_neighbor"], 0.0)

    for column in (
        "productive_beta_rows",
        "productive_templates",
        "hla_compatible_match_rows",
        "hla_compatible_templates",
        "viral_neighbor_match_rows",
        "viral_neighbor_templates",
        "exact_viral_reuse_match_rows",
        "exact_viral_reuse_templates",
        "boltz_modeled_viral_neighbor_match_rows",
    ):
        matrix[column] = (
            pd.to_numeric(
                matrix[column],
                errors="coerce",
            )
            .fillna(0)
            .astype(int)
        )

    return (
        matrix.sort_values(["sample_id", "epitope_id", "beta_group_id"])
        .loc[:, DENG_SPECIFICITY_PROFILE_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_specificity_epitope_matrix(
    profile_matrix: pd.DataFrame,
) -> pd.DataFrame:
    """Collapse Deng/Vilar beta-group profiles to sample-by-epitope scores."""
    if profile_matrix.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_EPITOPE_COLUMNS)

    data = profile_matrix.copy()
    _add_specificity_activity_flags(data)
    grouped = data.groupby(
        [
            "sample_id",
            "cohort_status",
            "input_material",
            "productive_beta_rows",
            "productive_templates",
            "rarefaction_depth",
            "epitope_id",
            "hla",
        ],
        dropna=False,
        sort=True,
    )
    summary = grouped.agg(
        donor_has_hla=("donor_has_hla", "max"),
        hla_compatible_beta_group_universe=("donor_has_hla", "sum"),
        hla_compatible_match_rows=("hla_compatible_match_rows", "sum"),
        hla_compatible_templates=("hla_compatible_templates", "sum"),
        hla_compatible_beta_groups=("_has_match", "sum"),
        viral_neighbor_match_rows=("viral_neighbor_match_rows", "sum"),
        viral_neighbor_templates=("viral_neighbor_templates", "sum"),
        viral_neighbor_beta_groups=("_has_viral_neighbor_match", "sum"),
        exact_viral_reuse_match_rows=("exact_viral_reuse_match_rows", "sum"),
        exact_viral_reuse_templates=("exact_viral_reuse_templates", "sum"),
        exact_viral_reuse_beta_groups=("_has_exact_viral_reuse_match", "sum"),
        boltz_modeled_viral_neighbor_beta_groups=(
            "_has_boltz_modeled_viral_neighbor_match",
            "sum",
        ),
        rarefied_beta_groups=("rarefied_match_probability", "sum"),
        rarefied_viral_neighbor_beta_groups=(
            "rarefied_viral_neighbor_match_probability",
            "sum",
        ),
    ).reset_index()

    _add_fraction(
        summary,
        "viral_neighbor_match_rows",
        "productive_beta_rows",
        "viral_neighbor_rows_per_million",
        scale=1_000_000.0,
    )
    _add_fraction(
        summary,
        "viral_neighbor_templates",
        "productive_templates",
        "viral_neighbor_template_fraction",
    )
    return summary.loc[:, DENG_SPECIFICITY_EPITOPE_COLUMNS].reset_index(drop=True)


def build_deng_specificity_sample_summary(
    epitope_matrix: pd.DataFrame,
) -> pd.DataFrame:
    """Collapse Deng/Vilar epitope profiles to one specificity score per sample."""
    if epitope_matrix.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_SAMPLE_COLUMNS)

    data = epitope_matrix.copy()
    for column in (
        "hla_compatible_match_rows",
        "viral_neighbor_match_rows",
        "exact_viral_reuse_match_rows",
    ):
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0)
    data["_has_compatible_epitope"] = data["donor_has_hla"].map(_bool)
    data["_has_hla_match"] = data["hla_compatible_match_rows"].gt(0)
    data["_has_viral_neighbor"] = data["viral_neighbor_match_rows"].gt(0)
    data["_has_exact_viral_reuse"] = data["exact_viral_reuse_match_rows"].gt(0)

    grouped = data.groupby(
        [
            "sample_id",
            "cohort_status",
            "input_material",
            "productive_beta_rows",
            "productive_templates",
            "rarefaction_depth",
        ],
        dropna=False,
        sort=True,
    )
    summary = grouped.agg(
        hla_compatible_epitope_universe=("_has_compatible_epitope", "sum"),
        hla_compatible_beta_group_universe=(
            "hla_compatible_beta_group_universe",
            "sum",
        ),
        hla_compatible_match_rows=("hla_compatible_match_rows", "sum"),
        hla_compatible_templates=("hla_compatible_templates", "sum"),
        hla_compatible_beta_groups=("hla_compatible_beta_groups", "sum"),
        hla_compatible_epitopes=("_has_hla_match", "sum"),
        viral_neighbor_match_rows=("viral_neighbor_match_rows", "sum"),
        viral_neighbor_templates=("viral_neighbor_templates", "sum"),
        viral_neighbor_beta_groups=("viral_neighbor_beta_groups", "sum"),
        viral_neighbor_epitopes=("_has_viral_neighbor", "sum"),
        exact_viral_reuse_match_rows=("exact_viral_reuse_match_rows", "sum"),
        exact_viral_reuse_templates=("exact_viral_reuse_templates", "sum"),
        exact_viral_reuse_beta_groups=("exact_viral_reuse_beta_groups", "sum"),
        exact_viral_reuse_epitopes=("_has_exact_viral_reuse", "sum"),
        boltz_modeled_viral_neighbor_beta_groups=(
            "boltz_modeled_viral_neighbor_beta_groups",
            "sum",
        ),
        rarefied_beta_groups=("rarefied_beta_groups", "sum"),
        rarefied_viral_neighbor_beta_groups=(
            "rarefied_viral_neighbor_beta_groups",
            "sum",
        ),
    ).reset_index()

    _add_fraction(
        summary,
        "viral_neighbor_match_rows",
        "productive_beta_rows",
        "viral_neighbor_rows_per_million",
        scale=1_000_000.0,
    )
    _add_fraction(
        summary,
        "viral_neighbor_templates",
        "productive_templates",
        "viral_neighbor_template_fraction",
    )
    return summary.loc[:, DENG_SPECIFICITY_SAMPLE_COLUMNS].reset_index(drop=True)


def build_deng_specificity_cohort_summary(
    sample_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize depth-adjusted Deng/Vilar LS-viral signal by cohort."""
    if sample_summary.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_COHORT_COLUMNS)

    data = sample_summary.copy()
    data = data.loc[
        data["cohort_status"].map(_text).ne("") & data["input_material"].map(_text).ne("")
    ].copy()
    if data.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_COHORT_COLUMNS)

    for column in (
        "productive_beta_rows",
        "hla_compatible_match_rows",
        "viral_neighbor_match_rows",
        "viral_neighbor_beta_groups",
        "viral_neighbor_epitopes",
        "rarefied_viral_neighbor_beta_groups",
        "viral_neighbor_rows_per_million",
    ):
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0)

    grouped = data.groupby(["cohort_status", "input_material"], sort=True)
    summary = grouped.agg(
        sample_count=("sample_id", "nunique"),
        positive_sample_count=("viral_neighbor_match_rows", _positive_count),
        median_productive_beta_rows=("productive_beta_rows", "median"),
        median_hla_compatible_match_rows=("hla_compatible_match_rows", "median"),
        median_viral_neighbor_beta_groups=("viral_neighbor_beta_groups", "median"),
        median_viral_neighbor_epitopes=("viral_neighbor_epitopes", "median"),
        median_rarefied_viral_neighbor_beta_groups=(
            "rarefied_viral_neighbor_beta_groups",
            "median",
        ),
        median_viral_neighbor_rows_per_million=(
            "viral_neighbor_rows_per_million",
            "median",
        ),
    )

    return (
        summary.reset_index()
        .assign(
            _status_order=lambda df: df["cohort_status"].map(_DENG_STATUS_ORDER),
            _material_order=lambda df: df["input_material"].map(_DENG_MATERIAL_ORDER),
        )
        .sort_values(["_status_order", "_material_order", "cohort_status"])
        .loc[:, DENG_SPECIFICITY_COHORT_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_specificity_status_model(
    sample_summary: pd.DataFrame,
    endpoints: Iterable[str] = (
        "rarefied_viral_neighbor_beta_groups",
        "viral_neighbor_beta_groups",
        "viral_neighbor_epitopes",
    ),
    permutations: int = 5_000,
    seed: int = 13,
) -> pd.DataFrame:
    """Compare Deng/Vilar cohort-status signal by permuting labels within material."""
    data = _prepare_deng_specificity_model_rows(sample_summary, endpoints)
    if data.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_STATUS_MODEL_COLUMNS)

    endpoints = tuple(endpoints)
    rows = []
    for endpoint in endpoints:
        for first_status, second_status in _DENG_SPECIFICITY_STATUS_CONTRASTS:
            rows.append(
                {
                    "endpoint": endpoint,
                    "first_status": first_status,
                    "second_status": second_status,
                    **_material_adjusted_status_difference(
                        data,
                        endpoint,
                        first_status,
                        second_status,
                    ),
                }
            )

    observed = {(row["endpoint"], row["first_status"], row["second_status"]): row for row in rows}
    abs_ge_counts = {key: 0 for key in observed}
    permuted_sums = {key: 0.0 for key in observed}
    permuted_sum_squares = {key: 0.0 for key in observed}

    permutation_count = max(0, int(permutations))
    rng = random.Random(seed)
    for _ in range(permutation_count):
        permuted = _permute_status_within_material(data, rng)
        for key, observed_row in observed.items():
            endpoint, first_status, second_status = key
            permuted_row = _material_adjusted_status_difference(
                permuted,
                endpoint,
                first_status,
                second_status,
            )
            diff = float(permuted_row["observed_material_adjusted_diff"])
            permuted_sums[key] += diff
            permuted_sum_squares[key] += diff * diff
            if abs(diff) >= abs(float(observed_row["observed_material_adjusted_diff"])):
                abs_ge_counts[key] += 1

    for row in rows:
        key = (row["endpoint"], row["first_status"], row["second_status"])
        row["contrast"] = f"{row['first_status']}_minus_{row['second_status']}"
        row["permutation_abs_ge_count"] = abs_ge_counts[key]
        row["permutation_count"] = permutation_count
        row["p_value_two_sided"] = (abs_ge_counts[key] + 1.0) / (permutation_count + 1.0)
        if permutation_count > 0:
            mean = permuted_sums[key] / permutation_count
            variance = (permuted_sum_squares[key] / permutation_count) - mean * mean
            row["permuted_mean"] = mean
            row["permuted_sd"] = math.sqrt(max(0.0, variance))
        else:
            row["permuted_mean"] = 0.0
            row["permuted_sd"] = 0.0

    return pd.DataFrame(rows).loc[:, DENG_SPECIFICITY_STATUS_MODEL_COLUMNS].reset_index(drop=True)


def build_deng_specificity_diversity(
    profile_matrix: pd.DataFrame,
) -> pd.DataFrame:
    """Score per-sample breadth and evenness of LS-viral beta-group profiles."""
    if profile_matrix.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_DIVERSITY_COLUMNS)

    data = profile_matrix.copy()
    columns = (
        "sample_id",
        "cohort_status",
        "input_material",
        "productive_beta_rows",
        "productive_templates",
        "rarefaction_depth",
        "rarefied_viral_neighbor_match_probability",
    )
    for column in columns:
        if column not in data:
            data[column] = ""
    for column in ("sample_id", "cohort_status", "input_material"):
        data[column] = data[column].map(_text)
    for column in (
        "productive_beta_rows",
        "productive_templates",
        "rarefaction_depth",
        "rarefied_viral_neighbor_match_probability",
    ):
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0.0)
    data = data.loc[data["sample_id"].ne("")].copy()
    if data.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_DIVERSITY_COLUMNS)

    rows = []
    group_columns = (
        "sample_id",
        "cohort_status",
        "input_material",
        "productive_beta_rows",
        "productive_templates",
        "rarefaction_depth",
    )
    for keys, group in data.groupby(list(group_columns), sort=True, dropna=False):
        rows.append(
            {
                **dict(zip(group_columns, keys)),
                **_deng_specificity_diversity_metrics(
                    group["rarefied_viral_neighbor_match_probability"]
                ),
            }
        )

    return pd.DataFrame(rows).loc[:, DENG_SPECIFICITY_DIVERSITY_COLUMNS].reset_index(drop=True)


def build_deng_specificity_diversity_status_model(
    diversity: pd.DataFrame,
    endpoints: Iterable[str] = (
        "viral_neighbor_signal_sum",
        "viral_neighbor_profile_effective_beta_groups",
        "viral_neighbor_profile_evenness",
        "viral_neighbor_top_beta_group_share",
    ),
    permutations: int = 5_000,
    seed: int = 43,
) -> pd.DataFrame:
    """Compare Deng/Vilar LS-viral profile diversity by cohort status."""
    model = build_deng_specificity_status_model(
        diversity,
        endpoints=endpoints,
        permutations=permutations,
        seed=seed,
    )
    if model.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_DIVERSITY_STATUS_MODEL_COLUMNS)

    return model.loc[:, DENG_SPECIFICITY_DIVERSITY_STATUS_MODEL_COLUMNS]


def build_deng_specificity_profile_clusters(
    profile_matrix: pd.DataFrame,
    n_clusters: int = 6,
) -> pd.DataFrame:
    """Cluster non-empty Deng/Vilar samples by their LS-viral beta-group profiles."""
    if profile_matrix.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_PROFILE_CLUSTER_COLUMNS)

    data = profile_matrix.copy()
    columns = (
        "sample_id",
        "cohort_status",
        "input_material",
        "productive_beta_rows",
        "productive_templates",
        "rarefaction_depth",
        "beta_group_id",
        "epitope_id",
        "hla",
        "rarefied_viral_neighbor_match_probability",
    )
    for column in columns:
        if column not in data:
            data[column] = ""
    for column in ("sample_id", "cohort_status", "input_material", "beta_group_id"):
        data[column] = data[column].map(_text)
    for column in ("epitope_id", "hla"):
        data[column] = data[column].fillna("").map(_text)
    for column in (
        "productive_beta_rows",
        "productive_templates",
        "rarefaction_depth",
        "rarefied_viral_neighbor_match_probability",
    ):
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0.0)
    data = data.loc[data["sample_id"].ne("") & data["beta_group_id"].ne("")].copy()
    if data.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_PROFILE_CLUSTER_COLUMNS)

    values = data.pivot_table(
        index="sample_id",
        columns="beta_group_id",
        values="rarefied_viral_neighbor_match_probability",
        aggfunc="sum",
        fill_value=0.0,
    ).astype(float)
    metadata = (
        data.sort_values("sample_id")
        .drop_duplicates("sample_id")
        .set_index("sample_id")
        .loc[values.index]
    )
    beta_metadata = (
        data.sort_values("beta_group_id")
        .drop_duplicates("beta_group_id")
        .set_index("beta_group_id")
    )

    signal_sum = values.sum(axis=1)
    positive_ids = signal_sum.loc[signal_sum.gt(0)].index
    profile_cluster = pd.Series("C00_no_signal", index=values.index, dtype=object)
    cluster_label = pd.Series("No LS-viral signal", index=values.index, dtype=object)
    if len(positive_ids):
        cluster_count = min(max(int(n_clusters), 1), len(positive_ids))
        normalized = values.loc[positive_ids].div(signal_sum.loc[positive_ids], axis=0)
        if cluster_count == 1:
            raw_clusters = pd.Series(0, index=positive_ids)
        else:
            model = AgglomerativeClustering(
                n_clusters=cluster_count,
                metric="cosine",
                linkage="average",
            )
            raw_clusters = pd.Series(
                model.fit_predict(normalized.to_numpy()),
                index=positive_ids,
            )
        cluster_summary = (
            pd.DataFrame(
                {
                    "raw_cluster": raw_clusters,
                    "signal_sum": signal_sum.loc[positive_ids],
                }
            )
            .groupby("raw_cluster")
            .agg(
                sample_count=("signal_sum", "size"),
                mean_signal_sum=("signal_sum", "mean"),
            )
            .reset_index()
            .sort_values(
                ["sample_count", "mean_signal_sum", "raw_cluster"],
                ascending=[False, False, True],
            )
        )
        cluster_ids = {
            int(row.raw_cluster): f"C{index:02d}"
            for index, row in enumerate(cluster_summary.itertuples(), start=1)
        }
        for raw_cluster, cluster_id in cluster_ids.items():
            members = raw_clusters.loc[raw_clusters.eq(raw_cluster)].index
            profile_cluster.loc[members] = cluster_id
            cluster_label.loc[members] = cluster_id

    dominant_signal = values.max(axis=1)
    dominant_beta_group = pd.Series("", index=values.index, dtype=object)
    dominant_beta_group.loc[positive_ids] = values.loc[positive_ids].idxmax(axis=1)
    dominant_epitope = dominant_beta_group.map(
        beta_metadata["epitope_id"].to_dict()
    ).fillna("")
    dominant_hla = dominant_beta_group.map(beta_metadata["hla"].to_dict()).fillna("")
    dominant_share = dominant_signal.div(signal_sum).fillna(0.0)
    diversity = values.apply(
        _deng_specificity_diversity_metrics,
        axis=1,
        result_type="expand",
    )

    result = metadata.loc[
        :,
        [
            "cohort_status",
            "input_material",
            "productive_beta_rows",
            "productive_templates",
            "rarefaction_depth",
        ],
    ].copy()
    result["profile_cluster"] = profile_cluster
    result["cluster_label"] = cluster_label
    result["viral_neighbor_signal_sum"] = diversity["viral_neighbor_signal_sum"]
    result["viral_neighbor_positive_beta_groups"] = diversity[
        "viral_neighbor_positive_beta_groups"
    ]
    result["viral_neighbor_profile_effective_beta_groups"] = diversity[
        "viral_neighbor_profile_effective_beta_groups"
    ]
    result["viral_neighbor_profile_evenness"] = diversity[
        "viral_neighbor_profile_evenness"
    ]
    result["viral_neighbor_top_beta_group_share"] = diversity[
        "viral_neighbor_top_beta_group_share"
    ]
    result["dominant_beta_group_id"] = dominant_beta_group
    result["dominant_epitope_id"] = dominant_epitope
    result["dominant_hla"] = dominant_hla
    result["dominant_signal"] = dominant_signal.where(signal_sum.gt(0), 0.0)
    result["dominant_signal_share"] = dominant_share.where(signal_sum.gt(0), 0.0)
    result = result.reset_index()

    for column in (
        "productive_beta_rows",
        "productive_templates",
        "rarefaction_depth",
        "viral_neighbor_positive_beta_groups",
    ):
        result[column] = pd.to_numeric(result[column], errors="coerce").fillna(0).astype(int)

    return (
        result.sort_values(
            ["profile_cluster", "viral_neighbor_signal_sum", "sample_id"],
            ascending=[True, False, True],
        )
        .loc[:, DENG_SPECIFICITY_PROFILE_CLUSTER_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_specificity_profile_cluster_summary(
    profile_clusters: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize cohort and material composition of Deng/Vilar profile clusters."""
    if profile_clusters.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_PROFILE_CLUSTER_SUMMARY_COLUMNS)

    data = profile_clusters.copy()
    for column in DENG_SPECIFICITY_PROFILE_CLUSTER_COLUMNS:
        if column not in data:
            data[column] = ""
    for column in (
        "profile_cluster",
        "cluster_label",
        "cohort_status",
        "input_material",
        "dominant_epitope_id",
    ):
        data[column] = data[column].map(_text)
    for column in (
        "viral_neighbor_signal_sum",
        "viral_neighbor_profile_effective_beta_groups",
        "viral_neighbor_top_beta_group_share",
    ):
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(0.0)
    data = data.loc[data["profile_cluster"].ne("")].copy()
    if data.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_PROFILE_CLUSTER_SUMMARY_COLUMNS)

    rows = []
    for (cluster_id, cluster_label), group in data.groupby(
        ["profile_cluster", "cluster_label"], sort=True
    ):
        rows.append(
            {
                "profile_cluster": cluster_id,
                "cluster_label": cluster_label,
                "sample_count": int(group["sample_id"].nunique()),
                "positive_sample_count": int(group["viral_neighbor_signal_sum"].gt(0).sum()),
                "control_sample_count": int(group["cohort_status"].eq("Control").sum()),
                "previvor_sample_count": int(group["cohort_status"].eq("Previvor").sum()),
                "survivor_sample_count": int(group["cohort_status"].eq("Survivor").sum()),
                "blood_sample_count": int(group["input_material"].eq("Blood").sum()),
                "pbmc_sample_count": int(group["input_material"].eq("PBMCs").sum()),
                "median_signal_sum": float(group["viral_neighbor_signal_sum"].median()),
                "median_effective_beta_groups": float(
                    group["viral_neighbor_profile_effective_beta_groups"].median()
                ),
                "median_top_beta_group_share": float(
                    group["viral_neighbor_top_beta_group_share"].median()
                ),
                "top_dominant_epitope_id": _top_text(group["dominant_epitope_id"]),
            }
        )

    return (
        pd.DataFrame(rows)
        .sort_values("profile_cluster")
        .loc[:, DENG_SPECIFICITY_PROFILE_CLUSTER_SUMMARY_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_specificity_epitope_status_model(
    epitope_matrix: pd.DataFrame,
    endpoints: Iterable[str] = (
        "rarefied_viral_neighbor_beta_groups",
        "viral_neighbor_beta_groups",
    ),
    permutations: int = 5_000,
    seed: int = 29,
) -> pd.DataFrame:
    """Compare Deng/Vilar cohort-status signal for each HLA-compatible epitope."""
    endpoints = tuple(endpoints)
    if epitope_matrix.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_EPITOPE_STATUS_MODEL_COLUMNS)

    data = epitope_matrix.copy()
    for column in ("epitope_id", "hla", "donor_has_hla"):
        if column not in data:
            data[column] = ""

    data["epitope_id"] = data["epitope_id"].map(_text)
    data["hla"] = data["hla"].map(_text)
    data["donor_has_hla"] = data["donor_has_hla"].map(_bool)
    data = data.loc[
        data["donor_has_hla"] & data["epitope_id"].ne("") & data["hla"].ne("")
    ].copy()
    if data.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_EPITOPE_STATUS_MODEL_COLUMNS)

    rows = []
    for index, ((epitope_id, hla), group) in enumerate(
        data.groupby(["epitope_id", "hla"], sort=True)
    ):
        model = build_deng_specificity_status_model(
            group,
            endpoints=endpoints,
            permutations=permutations,
            seed=seed + index,
        )
        if model.empty:
            continue
        model.insert(0, "hla", hla)
        model.insert(0, "epitope_id", epitope_id)
        rows.append(model)

    if not rows:
        return pd.DataFrame(columns=DENG_SPECIFICITY_EPITOPE_STATUS_MODEL_COLUMNS)

    return (
        pd.concat(rows, ignore_index=True)
        .loc[:, DENG_SPECIFICITY_EPITOPE_STATUS_MODEL_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_specificity_beta_group_status_drivers(
    profile_matrix: pd.DataFrame,
) -> pd.DataFrame:
    """Rank exact LS-viral beta groups by material-adjusted status differences."""
    if profile_matrix.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_BETA_GROUP_STATUS_DRIVER_COLUMNS)

    data = profile_matrix.copy()
    for column in (
        "sample_id",
        "cohort_status",
        "input_material",
        "beta_group_id",
        "epitope_id",
        "hla",
        "cdr3b",
        "trbv",
        "trbj",
        "donor_has_hla",
        "has_viral_neighbor",
        "viral_neighbor_match_rows",
        "rarefied_viral_neighbor_match_probability",
    ):
        if column not in data:
            data[column] = ""

    for column in (
        "sample_id",
        "cohort_status",
        "input_material",
        "beta_group_id",
        "epitope_id",
        "hla",
        "cdr3b",
        "trbv",
        "trbj",
    ):
        data[column] = data[column].map(_text)
    for column in ("donor_has_hla", "has_viral_neighbor"):
        data[column] = data[column].map(_bool)
    data["viral_neighbor_match_rows"] = (
        pd.to_numeric(data["viral_neighbor_match_rows"], errors="coerce")
        .fillna(0)
        .astype(int)
    )
    data["rarefied_viral_neighbor_match_probability"] = pd.to_numeric(
        data["rarefied_viral_neighbor_match_probability"],
        errors="coerce",
    ).fillna(0.0)

    data = data.loc[
        data["sample_id"].ne("")
        & data["cohort_status"].isin(_DENG_STATUS_ORDER)
        & data["input_material"].isin(_DENG_MATERIAL_ORDER)
        & data["donor_has_hla"]
        & data["has_viral_neighbor"]
        & data["beta_group_id"].ne("")
    ].copy()
    if data.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_BETA_GROUP_STATUS_DRIVER_COLUMNS)

    positive_ids = (
        data.groupby("beta_group_id")["viral_neighbor_match_rows"].transform("sum").gt(0)
    )
    data = data.loc[positive_ids].copy()
    if data.empty:
        return pd.DataFrame(columns=DENG_SPECIFICITY_BETA_GROUP_STATUS_DRIVER_COLUMNS)

    rows = []
    group_columns = ["beta_group_id", "epitope_id", "hla", "cdr3b", "trbv", "trbj"]
    for key, group in data.groupby(group_columns, sort=True):
        beta_group_id, epitope_id, hla, cdr3b, trbv, trbj = key
        for first_status, second_status in _DENG_SPECIFICITY_STATUS_CONTRASTS:
            first_rows = group.loc[group["cohort_status"].eq(first_status)]
            second_rows = group.loc[group["cohort_status"].eq(second_status)]
            status_difference = _material_adjusted_status_difference(
                group,
                "rarefied_viral_neighbor_match_probability",
                first_status,
                second_status,
            )
            rows.append(
                {
                    "beta_group_id": beta_group_id,
                    "epitope_id": epitope_id,
                    "hla": hla,
                    "cdr3b": cdr3b,
                    "trbv": trbv,
                    "trbj": trbj,
                    "contrast": f"{first_status}_minus_{second_status}",
                    "first_status": first_status,
                    "second_status": second_status,
                    **status_difference,
                    "first_positive_sample_count": int(
                        first_rows["viral_neighbor_match_rows"].gt(0).sum()
                    ),
                    "second_positive_sample_count": int(
                        second_rows["viral_neighbor_match_rows"].gt(0).sum()
                    ),
                    "first_match_rows": int(first_rows["viral_neighbor_match_rows"].sum()),
                    "second_match_rows": int(second_rows["viral_neighbor_match_rows"].sum()),
                }
            )

    if not rows:
        return pd.DataFrame(columns=DENG_SPECIFICITY_BETA_GROUP_STATUS_DRIVER_COLUMNS)

    drivers = pd.DataFrame(rows)
    drivers["abs_observed_material_adjusted_diff"] = drivers[
        "observed_material_adjusted_diff"
    ].abs()

    return (
        drivers.sort_values(
            [
                "abs_observed_material_adjusted_diff",
                "epitope_id",
                "beta_group_id",
                "contrast",
            ],
            ascending=[False, True, True, True],
        )
        .loc[:, DENG_SPECIFICITY_BETA_GROUP_STATUS_DRIVER_COLUMNS]
        .reset_index(drop=True)
    )


def build_deng_structure_priority_queue(
    hla_beta_group_summary: pd.DataFrame,
    candidate_shortlist: pd.DataFrame,
    boltz_run_summary: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Rank structure-ready viral candidates with external Deng beta support."""
    if hla_beta_group_summary.empty or candidate_shortlist.empty:
        return pd.DataFrame(columns=DENG_STRUCTURE_PRIORITY_COLUMNS)

    beta_groups = hla_beta_group_summary.copy()
    candidates = _normalize_deng_structure_candidate_rows(candidate_shortlist)
    if candidates.empty:
        return pd.DataFrame(columns=DENG_STRUCTURE_PRIORITY_COLUMNS)

    queue = candidates.merge(
        beta_groups,
        on=["epitope_id", "hla", "cdr3b", "trbv", "trbj"],
        how="inner",
        suffixes=("", "_beta_group"),
        validate="many_to_one",
    )
    if queue.empty:
        return pd.DataFrame(columns=DENG_STRUCTURE_PRIORITY_COLUMNS)

    succeeded_candidate_ids = _boltz_succeeded_candidate_ids(boltz_run_summary)
    queue["already_boltz_modeled"] = queue["candidate_id"].isin(succeeded_candidate_ids)

    for column in (
        "exact_cdr3b_reuse",
        "paired_alpha_available",
        "structure_ready",
        "likely_public_cmv",
        "already_boltz_modeled",
    ):
        queue[column] = queue[column].map(_bool)
    queue["ready_for_new_boltz"] = queue["structure_ready"] & ~queue["already_boltz_modeled"]
    queue["priority_tier"] = [
        _deng_structure_priority_tier(row) for row in queue.to_dict("records")
    ]
    queue["structure_priority_score"] = _deng_structure_priority_score(queue).round(3)
    queue["priority_reason"] = [
        _deng_structure_priority_reason(row) for row in queue.to_dict("records")
    ]

    queue = (
        queue.assign(
            _priority_tier_order=lambda df: df["priority_tier"].map(
                _DENG_STRUCTURE_PRIORITY_TIER_ORDER
            )
        )
        .sort_values(
            [
                "_priority_tier_order",
                "structure_priority_score",
                "sample_count",
                "hla_compatible_match_rows",
                "candidate_id",
            ],
            ascending=[True, False, False, False, True],
        )
        .reset_index(drop=True)
    )
    queue["structure_priority_rank"] = range(1, len(queue) + 1)

    return queue.loc[:, DENG_STRUCTURE_PRIORITY_COLUMNS]


def build_deng_beta_driver_structure_queue(
    structure_priority_queue: pd.DataFrame,
    beta_group_drivers: pd.DataFrame,
    boltz_run_summary: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Rank structure candidates by their strongest exact-beta status driver."""
    if structure_priority_queue.empty or beta_group_drivers.empty:
        return pd.DataFrame(columns=DENG_BETA_DRIVER_STRUCTURE_QUEUE_COLUMNS)

    queue = structure_priority_queue.copy()
    drivers = _top_deng_beta_group_drivers(beta_group_drivers)
    if drivers.empty:
        return pd.DataFrame(columns=DENG_BETA_DRIVER_STRUCTURE_QUEUE_COLUMNS)

    for column in ("beta_group_id", "candidate_id"):
        if column not in queue:
            queue[column] = ""
    queue["beta_group_id"] = queue["beta_group_id"].map(_text)
    queue["candidate_id"] = queue["candidate_id"].map(_text)

    driver_queue = queue.merge(
        drivers,
        on="beta_group_id",
        how="inner",
        validate="many_to_one",
    )
    if driver_queue.empty:
        return pd.DataFrame(columns=DENG_BETA_DRIVER_STRUCTURE_QUEUE_COLUMNS)

    succeeded_candidate_ids = _boltz_succeeded_candidate_ids(boltz_run_summary)
    for column in ("ready_for_new_boltz", "already_boltz_modeled"):
        if column not in driver_queue:
            driver_queue[column] = False
        driver_queue[column] = driver_queue[column].map(_bool)
    if succeeded_candidate_ids:
        driver_queue["already_boltz_modeled"] = (
            driver_queue["already_boltz_modeled"]
            | driver_queue["candidate_id"].isin(succeeded_candidate_ids)
        )
        driver_queue["ready_for_new_boltz"] = (
            driver_queue["ready_for_new_boltz"] & ~driver_queue["already_boltz_modeled"]
        )
    for column in ("structure_priority_score", "sample_count", "driver_abs_adjusted_diff"):
        if column not in driver_queue:
            driver_queue[column] = 0
        driver_queue[column] = pd.to_numeric(
            driver_queue[column],
            errors="coerce",
        ).fillna(0.0)

    driver_queue = (
        driver_queue.sort_values(
            [
                "ready_for_new_boltz",
                "already_boltz_modeled",
                "driver_abs_adjusted_diff",
                "structure_priority_score",
                "sample_count",
                "candidate_id",
            ],
            ascending=[False, True, False, False, False, True],
        )
        .reset_index(drop=True)
    )
    driver_queue["driver_structure_rank"] = range(1, len(driver_queue) + 1)

    for column in DENG_BETA_DRIVER_STRUCTURE_QUEUE_COLUMNS:
        if column not in driver_queue:
            driver_queue[column] = ""

    return driver_queue.loc[:, DENG_BETA_DRIVER_STRUCTURE_QUEUE_COLUMNS]


def build_deng_beta_driver_alpha_rescue_queue(
    beta_driver_structure_queue: pd.DataFrame,
    sequence_requirements: pd.DataFrame,
    sequence_fill_template: pd.DataFrame,
) -> pd.DataFrame:
    """List missing viral alpha chains that block Deng-supported structure drivers."""
    if beta_driver_structure_queue.empty or sequence_requirements.empty:
        return pd.DataFrame(columns=DENG_BETA_DRIVER_ALPHA_RESCUE_QUEUE_COLUMNS)

    queue = beta_driver_structure_queue.copy()
    for column in ("candidate_id", "driver_structure_rank"):
        if column not in queue:
            queue[column] = ""
    for column in ("structure_ready", "already_boltz_modeled"):
        if column not in queue:
            queue[column] = False
        queue[column] = queue[column].map(_bool)

    queue["candidate_id"] = queue["candidate_id"].map(_text)
    blocked = queue.loc[
        queue["candidate_id"].ne("")
        & ~queue["structure_ready"]
        & ~queue["already_boltz_modeled"]
    ].copy()
    if blocked.empty:
        return pd.DataFrame(columns=DENG_BETA_DRIVER_ALPHA_RESCUE_QUEUE_COLUMNS)

    requirements = _deng_viral_alpha_requirements(sequence_requirements)
    if requirements.empty:
        return pd.DataFrame(columns=DENG_BETA_DRIVER_ALPHA_RESCUE_QUEUE_COLUMNS)

    fill = _deng_alpha_fill_status(sequence_fill_template)
    rescue = blocked.merge(
        requirements,
        on="candidate_id",
        how="inner",
        validate="one_to_many",
    )
    if rescue.empty:
        return pd.DataFrame(columns=DENG_BETA_DRIVER_ALPHA_RESCUE_QUEUE_COLUMNS)

    rescue = rescue.merge(
        fill,
        on="sequence_target_id",
        how="left",
        validate="many_to_one",
    )
    rescue["fill_status"] = rescue["fill_status"].map(_text)
    rescue["missing_lookup_fields"] = rescue["missing_lookup_fields"].map(_text)
    rescue = rescue.loc[rescue["fill_status"].ne("filled")].copy()
    if rescue.empty:
        return pd.DataFrame(columns=DENG_BETA_DRIVER_ALPHA_RESCUE_QUEUE_COLUMNS)

    rescue["fill_status"] = rescue["fill_status"].where(
        rescue["fill_status"].ne(""),
        "missing_sequence_target",
    )
    rescue = rescue.sort_values(
        ["driver_structure_rank", "candidate_id", "sequence_target_id"]
    ).reset_index(drop=True)
    rescue["alpha_rescue_rank"] = range(1, len(rescue) + 1)

    for column in DENG_BETA_DRIVER_ALPHA_RESCUE_QUEUE_COLUMNS:
        if column not in rescue:
            rescue[column] = ""

    return rescue.loc[:, DENG_BETA_DRIVER_ALPHA_RESCUE_QUEUE_COLUMNS]


def build_deng_beta_driver_alpha_source_audit(
    alpha_rescue_queue: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
) -> pd.DataFrame:
    """Audit source records for missing viral alpha rescue candidates."""
    if alpha_rescue_queue.empty or viral_tcrs.empty:
        return pd.DataFrame(columns=DENG_BETA_DRIVER_ALPHA_SOURCE_AUDIT_COLUMNS)

    rescue = alpha_rescue_queue.copy()
    for column in ("viral_source_record", "alpha_rescue_rank"):
        if column not in rescue:
            rescue[column] = ""
    rescue["viral_source_record"] = rescue["viral_source_record"].map(_text)
    rescue = rescue.loc[rescue["viral_source_record"].ne("")].copy()
    if rescue.empty:
        return pd.DataFrame(columns=DENG_BETA_DRIVER_ALPHA_SOURCE_AUDIT_COLUMNS)

    viral = _deng_viral_tcr_alpha_audit_frame(viral_tcrs)
    audit = rescue.merge(
        viral,
        left_on="viral_source_record",
        right_on="source_record",
        how="left",
        validate="many_to_one",
    )
    audit = pd.concat(
        [
            _deng_alpha_source_audit_row(row, viral)
            for row in audit.to_dict("records")
        ],
        axis=1,
    ).T
    audit = audit.sort_values(["alpha_rescue_rank", "candidate_id"]).reset_index(drop=True)

    for column in DENG_BETA_DRIVER_ALPHA_SOURCE_AUDIT_COLUMNS:
        if column not in audit:
            audit[column] = ""

    return audit.loc[:, DENG_BETA_DRIVER_ALPHA_SOURCE_AUDIT_COLUMNS]


def write_normalized_archive(
    archive_path: Path,
    output_path: Path,
) -> None:
    """Normalize all TCR beta sample TSVs from a cached Deng/Vilar ZIP archive."""
    first = True
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with zipfile.ZipFile(archive_path) as archive:
        for member in sorted(archive.namelist()):
            if parse_archive_member(member) is None:
                continue
            normalized = normalize_archive_member(archive, member)
            normalized.to_csv(
                output_path,
                sep="\t",
                index=False,
                mode="w" if first else "a",
                header=first,
            )
            first = False


def parse_archive_member(archive_member: str) -> dict[str, str] | None:
    """Parse a Deng/Vilar ZIP member path into its sample ID and coarse prefix."""
    match = DENG_ARCHIVE_MEMBER_RE.match(archive_member)
    if not match:
        return None

    return {
        "sample_id": match.group("sample_id"),
        "sample_prefix": match.group("sample_prefix"),
    }


def fetch_zenodo_record(record_id: int) -> dict:
    """Fetch one Zenodo record metadata payload."""
    response = requests.get(
        f"https://zenodo.org/api/records/{record_id}",
        headers={"User-Agent": "tcr-mimicry-benchmark/0.1"},
        timeout=30,
    )
    response.raise_for_status()
    return response.json()


def normalize_adaptive_tcr_gene(value: str) -> str:
    """Normalize Adaptive TCRBV/TCRBJ gene strings to TRBV/TRBJ style."""
    normalized = normalize_tcr_gene(value)
    return re.sub(r"(?<=\D)0+(?=\d)", "", normalized)


def format_deng_hla_allele(value: object) -> str:
    """Collapse Deng/Vilar HLA calls to two-field HLA allele names."""
    text = _text(value).upper().replace("_", "-")
    if not text:
        return ""
    match = _DENG_HLA_RE.match(text)
    if not match:
        return ""
    locus, field1, field2 = match.groups()
    return f"HLA-{locus}*{field1}:{field2}"


_DENG_HLA_RE = re.compile(r"^(?:HLA[-_])?([A-Z0-9]+)\*(\d{2}):(\d{2})(?::\d{2,3}[A-Z]?)?$")

_DENG_SAMPLE_METADATA_COLUMN_MAP = {
    "Sample ID": "sample_id",
    "Input material": "input_material",
    "Institution": "institution",
    "Age": "age",
    "Status MMRd Cancer": "cohort_status",
    "MMRd Cancer type": "mmrd_cancer_type",
    "Gender": "gender",
    "Race": "race",
    "MMRgene": "mmr_gene",
    "DNA Mutation": "dna_mutation",
    "Vital Status (Alive/Deceased)": "vital_status",
    "HLA-A* Allele 1": "hla_a_1",
    "HLA-A* Allele 2": "hla_a_2",
    "HLA-B* Allele 1": "hla_b_1",
    "HLA-B* Allele 2": "hla_b_2",
    "HLA-C* Allele 1": "hla_c_1",
    "HLA-C* Allele 2": "hla_c_2",
    "HLA-DQA1* Allele 1": "hla_dqa1_1",
    "HLA-DQA1* Allele 2": "hla_dqa1_2",
    "HLA-DQB1* Allele 1": "hla_dqb1_1",
    "HLA-DQB1* Allele 2": "hla_dqb1_2",
    "HLA-DPA1* Allele 1": "hla_dpa1_1",
    "HLA-DPA1* Allele 2": "hla_dpa1_2",
    "HLA-DPB1* Allele 1": "hla_dpb1_1",
    "HLA-DPB1* Allele 2": "hla_dpb1_2",
}

_DENG_STATUS_ORDER = {
    "Control": 0,
    "Previvor": 1,
    "Survivor": 2,
}

_DENG_MATERIAL_ORDER = {
    "Blood": 0,
    "PBMCs": 1,
}

_DENG_BETA_ATLAS_COUNT_COLUMNS = (
    "productive_beta_rows",
    "productive_templates",
    "productive_seq_reads",
    "recurrent_ls_beta_rows",
    "recurrent_ls_beta_templates",
    "recurrent_ls_beta_groups",
    "recurrent_ls_epitopes",
    "viral_neighbor_ls_beta_rows",
    "viral_neighbor_ls_beta_templates",
    "viral_neighbor_ls_beta_groups",
    "viral_neighbor_ls_epitopes",
    "exact_viral_reuse_ls_beta_rows",
    "exact_viral_reuse_ls_beta_templates",
    "exact_viral_reuse_ls_beta_groups",
    "exact_viral_reuse_ls_epitopes",
    "vdjdb_viral_beta_rows",
    "vdjdb_viral_beta_templates",
)

_DENG_BETA_ATLAS_INTEGER_COLUMNS = (
    "productive_beta_rows",
    "productive_templates",
    "productive_seq_reads",
    "recurrent_ls_beta_rows",
    "recurrent_ls_beta_templates",
    "recurrent_ls_beta_groups",
    "recurrent_ls_epitopes",
    "viral_neighbor_ls_beta_rows",
    "viral_neighbor_ls_beta_templates",
    "viral_neighbor_ls_beta_groups",
    "viral_neighbor_ls_epitopes",
    "exact_viral_reuse_ls_beta_rows",
    "exact_viral_reuse_ls_beta_templates",
    "exact_viral_reuse_ls_beta_groups",
    "exact_viral_reuse_ls_epitopes",
    "vdjdb_viral_beta_rows",
    "vdjdb_viral_beta_templates",
)

_DENG_BETA_ATLAS_HLA_COMPATIBLE_COUNT_COLUMNS = (
    "hla_compatible_recurrent_ls_beta_rows",
    "hla_compatible_recurrent_ls_beta_templates",
    "hla_compatible_recurrent_ls_beta_groups",
    "hla_compatible_recurrent_ls_epitopes",
    "hla_compatible_viral_neighbor_ls_beta_rows",
    "hla_compatible_viral_neighbor_ls_beta_templates",
    "hla_compatible_viral_neighbor_ls_beta_groups",
    "hla_compatible_viral_neighbor_ls_epitopes",
    "hla_compatible_exact_viral_reuse_ls_beta_rows",
    "hla_compatible_exact_viral_reuse_ls_beta_templates",
    "hla_compatible_exact_viral_reuse_ls_beta_groups",
    "hla_compatible_exact_viral_reuse_ls_epitopes",
)

_DENG_BETA_ATLAS_COHORT_NUMERIC_COLUMNS = (
    "recurrent_ls_beta_rows",
    "viral_neighbor_ls_beta_rows",
    "exact_viral_reuse_ls_beta_rows",
    "recurrent_ls_beta_rows_per_million",
    "viral_neighbor_ls_beta_rows_per_million",
    "exact_viral_reuse_ls_beta_rows_per_million",
    "vdjdb_viral_beta_rows_per_million",
    "hla_compatible_recurrent_ls_beta_rows",
    "hla_compatible_viral_neighbor_ls_beta_rows",
    "hla_compatible_exact_viral_reuse_ls_beta_rows",
    "hla_compatible_recurrent_ls_beta_rows_per_million",
    "hla_compatible_viral_neighbor_ls_beta_rows_per_million",
    "hla_compatible_exact_viral_reuse_ls_beta_rows_per_million",
)

_DENG_DONOR_CLASS_I_HLA_COLUMNS = ("hla_a_1", "hla_a_2", "hla_b_1", "hla_b_2")

_DENG_SPECIFICITY_SAMPLE_COLUMNS = (
    "sample_id",
    "cohort_status",
    "input_material",
    "productive_beta_rows",
    "productive_templates",
    *_DENG_DONOR_CLASS_I_HLA_COLUMNS,
)

_DENG_SPECIFICITY_BETA_GROUP_COLUMNS = (
    "beta_group_id",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "boltz_succeeded_candidate_count",
)

_DENG_SPECIFICITY_STATUS_CONTRASTS = (
    ("Previvor", "Control"),
    ("Survivor", "Control"),
    ("Previvor", "Survivor"),
)

_DENG_STRUCTURE_PRIORITY_TIER_ORDER = {
    "ready_non_cmv": 0,
    "ready_public_cmv": 1,
    "already_modeled": 2,
    "blocked_missing_alpha": 3,
}


def _score_deng_beta_chunk(
    chunk: pd.DataFrame,
    beta_atlas: pd.DataFrame,
    viral_beta_reference: pd.DataFrame | None,
) -> pd.DataFrame:
    normalized = _normalize_deng_beta_chunk(chunk)
    atlas_matches = _match_deng_beta_atlas(normalized, beta_atlas)
    return _score_deng_beta_normalized_chunk(
        normalized,
        atlas_matches,
        viral_beta_reference,
    )


def _normalize_deng_beta_chunk(chunk: pd.DataFrame) -> pd.DataFrame:
    normalized = chunk.reset_index(drop=True).reset_index(names="_row_id").copy()
    normalized["sample_id"] = normalized["sample_id"].map(_text)
    _normalize_beta_keys(normalized)
    for column in ("templates", "seq_reads"):
        normalized[column] = pd.to_numeric(
            normalized[column],
            errors="coerce",
        ).fillna(0)
    return normalized


def _match_deng_beta_atlas(
    normalized: pd.DataFrame,
    beta_atlas: pd.DataFrame,
) -> pd.DataFrame:
    return normalized.merge(
        beta_atlas,
        on=list(DENG_BETA_MATCH_KEY_COLUMNS),
        how="inner",
    )


def _score_deng_beta_normalized_chunk(
    normalized: pd.DataFrame,
    atlas_matches: pd.DataFrame,
    viral_beta_reference: pd.DataFrame | None,
) -> pd.DataFrame:
    scored = (
        normalized.groupby("sample_id", sort=True)
        .agg(
            productive_beta_rows=("_row_id", "size"),
            productive_templates=("templates", "sum"),
            productive_seq_reads=("seq_reads", "sum"),
        )
        .reset_index()
    )

    _add_atlas_match_counts(
        scored,
        atlas_matches,
        "recurrent_ls",
    )
    _add_atlas_match_counts(
        scored,
        atlas_matches.loc[atlas_matches["has_viral_neighbor"].map(_bool)],
        "viral_neighbor_ls",
    )
    _add_atlas_match_counts(
        scored,
        atlas_matches.loc[atlas_matches["has_exact_viral_cdr3b_reuse"].map(_bool)],
        "exact_viral_reuse_ls",
    )

    if viral_beta_reference is None:
        viral_matches = normalized.iloc[0:0]
    else:
        viral_matches = normalized.merge(
            viral_beta_reference,
            on=list(DENG_BETA_MATCH_KEY_COLUMNS),
            how="inner",
        )
    _add_row_match_counts(scored, viral_matches, "vdjdb_viral_beta")

    for column in _DENG_BETA_ATLAS_COUNT_COLUMNS:
        if column not in scored:
            scored[column] = 0

    return scored.loc[:, ["sample_id", *_DENG_BETA_ATLAS_COUNT_COLUMNS]]


def _combine_deng_beta_scores(
    left: pd.DataFrame,
    right: pd.DataFrame,
    count_columns: Iterable[str] = _DENG_BETA_ATLAS_COUNT_COLUMNS,
) -> pd.DataFrame:
    count_columns = list(count_columns)
    return (
        pd.concat([left, right], ignore_index=True)
        .groupby("sample_id", sort=True, as_index=False)[count_columns]
        .sum()
        .reset_index(drop=True)
    )


def _sample_base(samples: pd.DataFrame, scored: pd.DataFrame) -> pd.DataFrame:
    sample_columns = ["sample_id", "sample_prefix"]
    if samples.empty:
        sample_ids = scored["sample_id"] if "sample_id" in scored else pd.Series(dtype=str)
        base = pd.DataFrame({"sample_id": sample_ids.drop_duplicates()})
        base["sample_prefix"] = ""
        return base

    return samples.loc[:, sample_columns].drop_duplicates().copy()


def _add_atlas_match_counts(
    scored: pd.DataFrame,
    matches: pd.DataFrame,
    prefix: str,
) -> None:
    rows = matches.drop_duplicates(["sample_id", "_row_id"])
    _copy_grouped_sum(
        scored,
        rows,
        "templates",
        f"{prefix}_beta_templates",
    )
    _copy_grouped_size(
        scored,
        rows,
        f"{prefix}_beta_rows",
    )
    _copy_grouped_nunique(
        scored,
        matches,
        "beta_group_id",
        f"{prefix}_beta_groups",
    )
    _copy_grouped_nunique(
        scored,
        matches,
        "epitope_id",
        f"{prefix}_epitopes",
    )


def _add_beta_atlas_sample_fractions(burden: pd.DataFrame) -> None:
    _add_fraction(
        burden,
        "recurrent_ls_beta_rows",
        "productive_beta_rows",
        "recurrent_ls_beta_rows_per_million",
        scale=1_000_000.0,
    )
    _add_fraction(
        burden,
        "recurrent_ls_beta_templates",
        "productive_templates",
        "recurrent_ls_beta_template_fraction",
    )
    _add_fraction(
        burden,
        "viral_neighbor_ls_beta_rows",
        "productive_beta_rows",
        "viral_neighbor_ls_beta_rows_per_million",
        scale=1_000_000.0,
    )
    _add_fraction(
        burden,
        "viral_neighbor_ls_beta_templates",
        "productive_templates",
        "viral_neighbor_ls_beta_template_fraction",
    )
    _add_fraction(
        burden,
        "exact_viral_reuse_ls_beta_rows",
        "productive_beta_rows",
        "exact_viral_reuse_ls_beta_rows_per_million",
        scale=1_000_000.0,
    )
    _add_fraction(
        burden,
        "exact_viral_reuse_ls_beta_templates",
        "productive_templates",
        "exact_viral_reuse_ls_beta_template_fraction",
    )
    _add_fraction(
        burden,
        "vdjdb_viral_beta_rows",
        "productive_beta_rows",
        "vdjdb_viral_beta_rows_per_million",
        scale=1_000_000.0,
    )
    _add_fraction(
        burden,
        "vdjdb_viral_beta_templates",
        "productive_templates",
        "vdjdb_viral_beta_template_fraction",
    )


def _add_hla_compatible_sample_fractions(burden: pd.DataFrame) -> None:
    for prefix in (
        "hla_compatible_recurrent_ls",
        "hla_compatible_viral_neighbor_ls",
        "hla_compatible_exact_viral_reuse_ls",
    ):
        _add_fraction(
            burden,
            f"{prefix}_beta_rows",
            "productive_beta_rows",
            f"{prefix}_beta_rows_per_million",
            scale=1_000_000.0,
        )
        _add_fraction(
            burden,
            f"{prefix}_beta_templates",
            "productive_templates",
            f"{prefix}_beta_template_fraction",
        )


def _add_donor_hla_compatibility(
    matches: pd.DataFrame,
    donor_hlas: dict[str, frozenset[str]],
) -> None:
    matches["donor_has_hla"] = [
        format_deng_hla_allele(hla) in donor_hlas.get(sample_id, frozenset())
        for sample_id, hla in zip(matches["sample_id"], matches["hla"])
    ]


def _donor_class_i_hlas_by_sample(
    metadata: pd.DataFrame,
) -> dict[str, frozenset[str]]:
    if metadata.empty:
        return {}

    donor_hlas = {}
    for row in metadata.loc[:, ("sample_id", *_DENG_DONOR_CLASS_I_HLA_COLUMNS)].to_dict("records"):
        sample_id = _text(row["sample_id"])
        alleles = {
            format_deng_hla_allele(row[column]) for column in _DENG_DONOR_CLASS_I_HLA_COLUMNS
        }
        alleles.discard("")
        donor_hlas[sample_id] = frozenset(alleles)

    return donor_hlas


def _deng_hla_match_metadata(metadata: pd.DataFrame) -> pd.DataFrame:
    columns = (
        "sample_id",
        "input_material",
        "cohort_status",
        *_DENG_DONOR_CLASS_I_HLA_COLUMNS,
    )
    if metadata.empty:
        return pd.DataFrame(columns=columns)

    return metadata.loc[:, columns].drop_duplicates("sample_id")


def _format_deng_hla_match_rows(
    matches: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    match_rows = matches.loc[
        :,
        (
            "sample_id",
            "cdr3b",
            "trbv",
            "trbj",
            "templates",
            "seq_reads",
            "beta_group_id",
            "epitope_id",
            "hla",
            "donor_has_hla",
            "has_viral_neighbor",
            "has_exact_viral_cdr3b_reuse",
        ),
    ].merge(metadata, on="sample_id", how="left")

    for column in DENG_BETA_ATLAS_HLA_MATCH_COLUMNS:
        if column not in match_rows:
            match_rows[column] = False if column == "donor_has_hla" else ""

    return match_rows.loc[:, DENG_BETA_ATLAS_HLA_MATCH_COLUMNS]


def _annotate_hla_compatible_burden(
    burden: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    annotated = burden.merge(
        metadata.loc[:, DENG_SAMPLE_METADATA_COLUMNS]
        .drop_duplicates("sample_id")
        .drop(columns="sample_prefix"),
        on="sample_id",
        how="left",
        validate="one_to_one",
    )

    for column in DENG_BETA_ATLAS_HLA_COMPATIBLE_BURDEN_COLUMNS:
        if column not in annotated:
            annotated[column] = ""
        if column != "age":
            annotated[column] = annotated[column].fillna("")

    annotated["age"] = pd.to_numeric(
        annotated["age"],
        errors="coerce",
    ).astype("Int64")
    return annotated


def _compatible_hla_matches(matches: pd.DataFrame) -> pd.DataFrame:
    if matches.empty:
        return pd.DataFrame(columns=DENG_BETA_ATLAS_HLA_MATCH_COLUMNS)

    data = matches.loc[matches["donor_has_hla"].map(_bool)].copy()
    for column in DENG_BETA_ATLAS_HLA_MATCH_COLUMNS:
        if column not in data:
            data[column] = False if column == "donor_has_hla" else ""
    return data.loc[:, DENG_BETA_ATLAS_HLA_MATCH_COLUMNS]


def _prepare_hla_match_summary_rows(matches: pd.DataFrame) -> pd.DataFrame:
    data = matches.copy()
    for column in ("epitope_id", "hla", "sample_id", "input_material", "cohort_status"):
        data[column] = data[column].map(_text)
    for column in ("has_viral_neighbor", "has_exact_viral_cdr3b_reuse"):
        data[column] = data[column].map(_bool).astype(int)
    data["templates"] = pd.to_numeric(data["templates"], errors="coerce").fillna(0)
    data["blood_sample_id"] = data["sample_id"].where(
        data["input_material"].eq("Blood"),
        pd.NA,
    )
    data["pbmc_sample_id"] = data["sample_id"].where(
        data["input_material"].eq("PBMCs"),
        pd.NA,
    )
    data["control_sample_id"] = data["sample_id"].where(
        data["cohort_status"].eq("Control"),
        pd.NA,
    )
    data["previvor_sample_id"] = data["sample_id"].where(
        data["cohort_status"].eq("Previvor"),
        pd.NA,
    )
    data["survivor_sample_id"] = data["sample_id"].where(
        data["cohort_status"].eq("Survivor"),
        pd.NA,
    )
    return data


def _deng_cohort_material_sample_counts(burden: pd.DataFrame) -> pd.DataFrame:
    if burden.empty:
        return pd.DataFrame(columns=("cohort_status", "input_material", "cohort_sample_count"))

    data = burden.copy()
    data["cohort_status"] = data["cohort_status"].map(_text)
    data["input_material"] = data["input_material"].map(_text)
    data = data.loc[data["cohort_status"].ne("") & data["input_material"].ne("")]
    return (
        data.groupby(["cohort_status", "input_material"], as_index=False)
        .agg(cohort_sample_count=("sample_id", "nunique"))
        .reset_index(drop=True)
    )


def _deng_beta_group_annotations(beta_groups: pd.DataFrame) -> pd.DataFrame:
    columns = (
        "beta_group_id",
        "has_viral_neighbor",
        "has_exact_viral_cdr3b_reuse",
        "exact_viral_cdr3b_reuse_count",
        "viral_neighbor_count",
        "unique_viral_species",
        "nearest_cdr3b_edit_distance",
        "best_cdr3b_edit_similarity",
        "best_peptide_edit_similarity",
        "best_viral_antigen_species",
        "best_viral_epitope",
    )
    if beta_groups.empty:
        return pd.DataFrame(columns=columns)

    annotations = beta_groups.loc[:, [column for column in columns if column in beta_groups]].copy()
    for column in columns:
        if column not in annotations:
            annotations[column] = False if column.startswith("has_") else ""

    return annotations.loc[:, columns].drop_duplicates("beta_group_id")


def _deng_beta_group_model_tags(
    candidate_shortlist: pd.DataFrame | None,
    boltz_run_summary: pd.DataFrame | None,
) -> pd.DataFrame:
    columns = (
        "epitope_id",
        "hla",
        "cdr3b",
        "trbv",
        "trbj",
        "structure_ready_candidate_count",
        "boltz_succeeded_candidate_count",
        "modeled_viral_species",
    )
    if candidate_shortlist is None or candidate_shortlist.empty:
        return pd.DataFrame(columns=columns)

    candidates = candidate_shortlist.rename(
        columns={
            "ls_epitope": "epitope_id",
            "ls_hla": "hla",
            "ls_cdr3b": "cdr3b",
            "ls_trbv": "trbv",
            "ls_trbj": "trbj",
        }
    ).copy()
    for column in columns[:5]:
        if column not in candidates:
            candidates[column] = ""
    for column in ("candidate_id", "viral_antigen_species"):
        if column not in candidates:
            candidates[column] = ""
    if "structure_ready" not in candidates:
        candidates["structure_ready"] = False

    _normalize_beta_keys(candidates)
    for column in ("epitope_id", "hla", "candidate_id", "viral_antigen_species"):
        candidates[column] = candidates[column].map(_text)
    candidates = candidates.loc[candidates.loc[:, columns[:5]].ne("").all(axis=1)].copy()
    candidates["structure_ready"] = candidates["structure_ready"].map(_bool)

    succeeded_candidate_ids = _boltz_succeeded_candidate_ids(boltz_run_summary)
    candidates["boltz_succeeded"] = candidates["candidate_id"].isin(succeeded_candidate_ids)

    rows = []
    for keys, group in candidates.groupby(list(columns[:5]), sort=True):
        modeled_species = group.loc[
            group["boltz_succeeded"],
            "viral_antigen_species",
        ].map(_text)
        modeled_species = sorted(set(modeled_species.loc[modeled_species.ne("")]))
        rows.append(
            {
                **dict(zip(columns[:5], keys)),
                "structure_ready_candidate_count": int(
                    group.loc[group["structure_ready"], "candidate_id"].nunique()
                ),
                "boltz_succeeded_candidate_count": int(
                    group.loc[group["boltz_succeeded"], "candidate_id"].nunique()
                ),
                "modeled_viral_species": ";".join(modeled_species),
            }
        )

    return pd.DataFrame(rows, columns=columns)


def _deng_specificity_samples(burden: pd.DataFrame) -> pd.DataFrame:
    samples = burden.copy()
    for column in _DENG_SPECIFICITY_SAMPLE_COLUMNS:
        if column not in samples:
            samples[column] = ""
    for column in ("sample_id", "cohort_status", "input_material"):
        samples[column] = samples[column].map(_text)
    for column in ("productive_beta_rows", "productive_templates"):
        samples[column] = (
            pd.to_numeric(
                samples[column],
                errors="coerce",
            )
            .fillna(0)
            .astype(int)
        )

    return (
        samples.loc[samples["sample_id"].ne(""), _DENG_SPECIFICITY_SAMPLE_COLUMNS]
        .drop_duplicates("sample_id")
        .reset_index(drop=True)
    )


def _deng_specificity_beta_groups(beta_group_summary: pd.DataFrame) -> pd.DataFrame:
    beta_groups = beta_group_summary.copy()
    for column in _DENG_SPECIFICITY_BETA_GROUP_COLUMNS:
        if column not in beta_groups:
            beta_groups[column] = False if column.startswith("has_") else ""

    for column in ("beta_group_id", "epitope_id", "hla", "cdr3b", "trbv", "trbj"):
        beta_groups[column] = beta_groups[column].map(_text)
    _normalize_beta_keys(beta_groups)
    for column in ("has_viral_neighbor", "has_exact_viral_cdr3b_reuse"):
        beta_groups[column] = beta_groups[column].map(_bool)
    beta_groups["boltz_succeeded_candidate_count"] = (
        pd.to_numeric(
            beta_groups["boltz_succeeded_candidate_count"],
            errors="coerce",
        )
        .fillna(0)
        .astype(int)
    )

    return (
        beta_groups.loc[
            beta_groups["beta_group_id"].ne("")
            & beta_groups["epitope_id"].ne("")
            & beta_groups["hla"].ne("")
        ]
        .sort_values(["epitope_id", "beta_group_id"])
        .drop_duplicates("beta_group_id")
        .loc[:, _DENG_SPECIFICITY_BETA_GROUP_COLUMNS]
        .reset_index(drop=True)
    )


def _deng_specificity_hit_counts(matches: pd.DataFrame) -> pd.DataFrame:
    columns = (
        "sample_id",
        "beta_group_id",
        "hla_compatible_match_rows",
        "hla_compatible_templates",
    )
    if matches.empty:
        return pd.DataFrame(columns=columns)

    data = matches.copy()
    for column in ("sample_id", "beta_group_id"):
        data[column] = data[column].map(_text)
    data["templates"] = pd.to_numeric(
        data["templates"],
        errors="coerce",
    ).fillna(0)
    if "donor_has_hla" in data:
        data = data.loc[data["donor_has_hla"].map(_bool)]
    data = data.loc[data["sample_id"].ne("") & data["beta_group_id"].ne("")]
    if data.empty:
        return pd.DataFrame(columns=columns)

    return (
        data.groupby(["sample_id", "beta_group_id"], as_index=False, sort=True)
        .agg(
            hla_compatible_match_rows=("templates", "size"),
            hla_compatible_templates=("templates", "sum"),
        )
        .loc[:, columns]
    )


def _add_specificity_activity_flags(data: pd.DataFrame) -> None:
    data["_has_match"] = (
        pd.to_numeric(
            data["hla_compatible_match_rows"],
            errors="coerce",
        )
        .fillna(0)
        .gt(0)
    )
    data["_has_viral_neighbor_match"] = (
        pd.to_numeric(
            data["viral_neighbor_match_rows"],
            errors="coerce",
        )
        .fillna(0)
        .gt(0)
    )
    data["_has_exact_viral_reuse_match"] = (
        pd.to_numeric(
            data["exact_viral_reuse_match_rows"],
            errors="coerce",
        )
        .fillna(0)
        .gt(0)
    )
    data["_has_boltz_modeled_viral_neighbor_match"] = (
        pd.to_numeric(
            data["boltz_modeled_viral_neighbor_match_rows"],
            errors="coerce",
        )
        .fillna(0)
        .gt(0)
    )


def _rarefied_hit_probability(
    population_size: object,
    hit_count: object,
    rarefaction_depth: int,
) -> float:
    population = _int(population_size)
    hits = _int(hit_count)
    draws = min(int(rarefaction_depth), population)
    if population <= 0 or hits <= 0 or draws <= 0:
        return 0.0
    if draws > population - hits:
        return 1.0

    log_miss = (
        math.lgamma(population - hits + 1)
        - math.lgamma(population - hits - draws + 1)
        - math.lgamma(population + 1)
        + math.lgamma(population - draws + 1)
    )
    return 1.0 - math.exp(min(log_miss, 0.0))


def _prepare_deng_specificity_model_rows(
    sample_summary: pd.DataFrame,
    endpoints: Iterable[str],
) -> pd.DataFrame:
    columns = ("sample_id", "cohort_status", "input_material", *tuple(endpoints))
    if sample_summary.empty:
        return pd.DataFrame(columns=columns)

    data = sample_summary.copy()
    for column in columns:
        if column not in data:
            data[column] = ""
    for column in ("sample_id", "cohort_status", "input_material"):
        data[column] = data[column].map(_text)
    data = data.loc[
        data["sample_id"].ne("")
        & data["cohort_status"].isin(_DENG_STATUS_ORDER)
        & data["input_material"].isin(_DENG_MATERIAL_ORDER)
    ].copy()
    for endpoint in endpoints:
        data[endpoint] = pd.to_numeric(data[endpoint], errors="coerce").fillna(0.0)

    return data.loc[:, columns].reset_index(drop=True)


def _material_adjusted_status_difference(
    data: pd.DataFrame,
    endpoint: str,
    first_status: str,
    second_status: str,
) -> dict[str, float | int]:
    material_rows = []
    for material in _DENG_MATERIAL_ORDER:
        material_data = data.loc[data["input_material"].eq(material)]
        first_values = material_data.loc[
            material_data["cohort_status"].eq(first_status),
            endpoint,
        ]
        second_values = material_data.loc[
            material_data["cohort_status"].eq(second_status),
            endpoint,
        ]
        if first_values.empty or second_values.empty:
            continue

        material_rows.append(
            (
                float(first_values.mean()),
                float(second_values.mean()),
            )
        )

    if material_rows:
        first_mean = sum(row[0] for row in material_rows) / len(material_rows)
        second_mean = sum(row[1] for row in material_rows) / len(material_rows)
    else:
        first_mean = 0.0
        second_mean = 0.0

    return {
        "first_sample_count": int(data["cohort_status"].eq(first_status).sum()),
        "second_sample_count": int(data["cohort_status"].eq(second_status).sum()),
        "material_count": len(material_rows),
        "first_material_adjusted_mean": first_mean,
        "second_material_adjusted_mean": second_mean,
        "observed_material_adjusted_diff": first_mean - second_mean,
    }


def _permute_status_within_material(
    data: pd.DataFrame,
    rng: random.Random,
) -> pd.DataFrame:
    permuted = data.copy()
    for index in permuted.groupby("input_material").groups.values():
        statuses = permuted.loc[index, "cohort_status"].tolist()
        rng.shuffle(statuses)
        permuted.loc[index, "cohort_status"] = statuses
    return permuted


def _deng_specificity_diversity_metrics(values: pd.Series) -> dict[str, float | int]:
    positive = pd.to_numeric(values, errors="coerce").fillna(0.0)
    positive = positive.loc[positive.gt(0)]
    positive_count = int(positive.shape[0])
    signal_sum = float(positive.sum())
    if signal_sum <= 0:
        return {
            "viral_neighbor_signal_sum": 0.0,
            "viral_neighbor_positive_beta_groups": 0,
            "viral_neighbor_profile_shannon": 0.0,
            "viral_neighbor_profile_effective_beta_groups": 0.0,
            "viral_neighbor_profile_gini_simpson": 0.0,
            "viral_neighbor_profile_evenness": 0.0,
            "viral_neighbor_top_beta_group_share": 0.0,
        }

    shares = positive / signal_sum
    shannon = -float((shares * shares.map(math.log)).sum())
    gini_simpson = 1.0 - float((shares * shares).sum())
    evenness = shannon / math.log(positive_count) if positive_count > 1 else 1.0

    return {
        "viral_neighbor_signal_sum": signal_sum,
        "viral_neighbor_positive_beta_groups": positive_count,
        "viral_neighbor_profile_shannon": shannon,
        "viral_neighbor_profile_effective_beta_groups": math.exp(shannon),
        "viral_neighbor_profile_gini_simpson": gini_simpson,
        "viral_neighbor_profile_evenness": evenness,
        "viral_neighbor_top_beta_group_share": float(shares.max()),
    }


def _top_text(values: pd.Series) -> str:
    texts = values.map(_text)
    counts = texts.loc[texts.ne("")].value_counts()
    if counts.empty:
        return ""

    top_count = int(counts.max())
    return min(counts.loc[counts.eq(top_count)].index)


def _boltz_succeeded_candidate_ids(
    boltz_run_summary: pd.DataFrame | None,
) -> frozenset[str]:
    if boltz_run_summary is None or boltz_run_summary.empty:
        return frozenset()

    data = boltz_run_summary.copy()
    if "candidate_id" not in data:
        return frozenset()
    if "boltz_status" in data:
        data = data.loc[data["boltz_status"].map(_text).eq("succeeded")]

    return frozenset(data["candidate_id"].map(_text))


def _normalize_deng_structure_candidate_rows(
    candidate_shortlist: pd.DataFrame,
) -> pd.DataFrame:
    rename_columns = {
        "ls_epitope": "epitope_id",
        "ls_hla": "hla",
        "ls_cdr3b": "cdr3b",
        "ls_trbv": "trbv",
        "ls_trbj": "trbj",
    }
    candidates = candidate_shortlist.rename(columns=rename_columns).copy()
    for column in DENG_STRUCTURE_PRIORITY_COLUMNS:
        if column in (
            "structure_priority_rank",
            "structure_priority_score",
            "priority_tier",
            "ready_for_new_boltz",
            "already_boltz_modeled",
            "priority_reason",
            "beta_group_id",
            "hla_compatible_match_rows",
            "viral_neighbor_match_rows",
            "exact_viral_reuse_match_rows",
            "sample_count",
            "blood_sample_count",
            "pbmc_sample_count",
            "control_sample_count",
            "previvor_sample_count",
            "survivor_sample_count",
            "templates",
        ):
            continue
        if column not in candidates:
            candidates[column] = False if column.startswith(("is_", "has_")) else ""

    for column in ("epitope_id", "hla", "candidate_id", "viral_antigen_species"):
        candidates[column] = candidates[column].map(_text)
    _normalize_beta_keys(candidates)

    return candidates.loc[
        candidates["candidate_id"].ne("")
        & candidates.loc[:, ["epitope_id", "hla", "cdr3b", "trbv", "trbj"]].ne("").all(axis=1)
    ].copy()


def _deng_structure_priority_score(queue: pd.DataFrame) -> pd.Series:
    triage = pd.to_numeric(queue["triage_score"], errors="coerce").fillna(0)
    samples = pd.to_numeric(queue["sample_count"], errors="coerce").fillna(0)
    rows = pd.to_numeric(
        queue["hla_compatible_match_rows"],
        errors="coerce",
    ).fillna(0)
    exact = queue["exact_cdr3b_reuse"].map(_bool).astype(int)
    paired_alpha = queue["paired_alpha_available"].map(_bool).astype(int)
    structure_ready = queue["structure_ready"].map(_bool).astype(int)
    public_cmv = queue["likely_public_cmv"].map(_bool).astype(int)
    already_modeled = queue["already_boltz_modeled"].map(_bool).astype(int)

    return (
        triage
        + samples.pow(0.5)
        + rows.pow(0.5)
        + 2.0 * exact
        + paired_alpha
        + structure_ready
        - 3.0 * public_cmv
        - 6.0 * already_modeled
    )


def _deng_structure_priority_tier(row: dict) -> str:
    if _bool(row.get("already_boltz_modeled")):
        return "already_modeled"
    if not _bool(row.get("structure_ready")):
        return "blocked_missing_alpha"
    if _bool(row.get("likely_public_cmv")):
        return "ready_public_cmv"
    return "ready_non_cmv"


def _deng_structure_priority_reason(row: dict) -> str:
    sample_count = int(row.get("sample_count", 0) or 0)
    reasons = [
        f"{sample_count} HLA-compatible Deng samples",
        "exact viral CDR3b reuse"
        if _bool(row.get("exact_cdr3b_reuse"))
        else f"viral CDR3b edit distance {row.get('best_cdr3b_edit_distance')}",
    ]
    if _bool(row.get("structure_ready")):
        reasons.append("structure ready")
    else:
        reasons.append("missing paired alpha or sequence")
    if _bool(row.get("likely_public_cmv")):
        reasons.append("public CMV downweighted")
    if _bool(row.get("already_boltz_modeled")):
        reasons.append("already modeled")
    return "; ".join(reasons)


def _top_deng_beta_group_drivers(beta_group_drivers: pd.DataFrame) -> pd.DataFrame:
    if beta_group_drivers.empty or "beta_group_id" not in beta_group_drivers:
        return pd.DataFrame(
            columns=[
                "beta_group_id",
                "driver_contrast",
                "driver_abs_adjusted_diff",
                "driver_observed_material_adjusted_diff",
                "driver_first_positive_sample_count",
                "driver_second_positive_sample_count",
                "driver_first_match_rows",
                "driver_second_match_rows",
            ]
        )

    drivers = beta_group_drivers.copy()
    for column in (
        "beta_group_id",
        "contrast",
        "abs_observed_material_adjusted_diff",
        "observed_material_adjusted_diff",
        "first_positive_sample_count",
        "second_positive_sample_count",
        "first_match_rows",
        "second_match_rows",
    ):
        if column not in drivers:
            drivers[column] = ""
    drivers["beta_group_id"] = drivers["beta_group_id"].map(_text)
    for column in (
        "abs_observed_material_adjusted_diff",
        "observed_material_adjusted_diff",
        "first_positive_sample_count",
        "second_positive_sample_count",
        "first_match_rows",
        "second_match_rows",
    ):
        drivers[column] = pd.to_numeric(drivers[column], errors="coerce").fillna(0.0)

    drivers = drivers.loc[drivers["beta_group_id"].ne("")].copy()
    if drivers.empty:
        return drivers

    contrast_order = {
        "Previvor_minus_Control": 0,
        "Survivor_minus_Control": 1,
        "Previvor_minus_Survivor": 2,
    }
    drivers["_contrast_order"] = drivers["contrast"].map(contrast_order).fillna(99)
    drivers = drivers.sort_values(
        [
            "abs_observed_material_adjusted_diff",
            "_contrast_order",
            "beta_group_id",
        ],
        ascending=[False, True, True],
    ).drop_duplicates("beta_group_id")

    return (
        drivers.rename(
            columns={
                "contrast": "driver_contrast",
                "abs_observed_material_adjusted_diff": "driver_abs_adjusted_diff",
                "observed_material_adjusted_diff": (
                    "driver_observed_material_adjusted_diff"
                ),
                "first_positive_sample_count": "driver_first_positive_sample_count",
                "second_positive_sample_count": "driver_second_positive_sample_count",
                "first_match_rows": "driver_first_match_rows",
                "second_match_rows": "driver_second_match_rows",
            }
        )
        .loc[
            :,
            [
                "beta_group_id",
                "driver_contrast",
                "driver_abs_adjusted_diff",
                "driver_observed_material_adjusted_diff",
                "driver_first_positive_sample_count",
                "driver_second_positive_sample_count",
                "driver_first_match_rows",
                "driver_second_match_rows",
            ],
        ]
        .reset_index(drop=True)
    )


def _deng_viral_alpha_requirements(
    sequence_requirements: pd.DataFrame,
) -> pd.DataFrame:
    columns = (
        "candidate_id",
        "sequence_target_id",
        "target_context",
        "sequence_role",
        "sequence_name",
    )
    requirements = sequence_requirements.copy()
    for column in columns:
        if column not in requirements:
            requirements[column] = ""
        requirements[column] = requirements[column].map(_text)

    return (
        requirements.loc[
            requirements["candidate_id"].ne("")
            & requirements["sequence_target_id"].ne("")
            & requirements["target_context"].eq("viral")
            & requirements["sequence_role"].eq("tcr_alpha_variable"),
            ["candidate_id", "sequence_target_id", "sequence_name"],
        ]
        .drop_duplicates()
        .reset_index(drop=True)
    )


def _deng_alpha_fill_status(sequence_fill_template: pd.DataFrame) -> pd.DataFrame:
    columns = (
        "sequence_target_id",
        "fill_status",
        "missing_lookup_fields",
    )
    if sequence_fill_template.empty:
        return pd.DataFrame(columns=columns)

    fill = sequence_fill_template.copy()
    for column in columns:
        if column not in fill:
            fill[column] = ""
        fill[column] = fill[column].map(_text)

    return (
        fill.loc[fill["sequence_target_id"].ne(""), columns]
        .drop_duplicates("sequence_target_id")
        .reset_index(drop=True)
    )


def _deng_viral_tcr_alpha_audit_frame(viral_tcrs: pd.DataFrame) -> pd.DataFrame:
    columns = (
        "source_record",
        "reference",
        "epitope",
        "antigen_species",
        "cdr3a",
        "trav",
        "traj",
        "cdr3b",
        "trbv",
        "trbj",
    )
    viral = viral_tcrs.copy()
    for column in columns:
        if column not in viral:
            viral[column] = ""
        viral[column] = viral[column].map(_text)

    return viral.loc[:, columns].drop_duplicates("source_record").reset_index(drop=True)


def _deng_alpha_source_audit_row(row: dict, viral: pd.DataFrame) -> pd.Series:
    reference = _text(row.get("reference"))
    epitope = _text(row.get("epitope"))
    antigen_species = _text(row.get("antigen_species"))
    cdr3b = _text(row.get("cdr3b_y"))
    trbv = _text(row.get("trbv_y"))
    trbj = _text(row.get("trbj_y"))
    exact_record_has_paired_alpha = _has_paired_alpha_fields(row)

    source_epitope = viral.loc[
        viral["reference"].eq(reference)
        & viral["epitope"].eq(epitope)
        & viral["antigen_species"].eq(antigen_species)
    ].copy()
    same_beta = source_epitope.loc[
        source_epitope["cdr3b"].eq(cdr3b)
        & source_epitope["trbv"].eq(trbv)
        & source_epitope["trbj"].eq(trbj)
    ]
    paired = source_epitope.loc[
        source_epitope.apply(_has_paired_alpha_fields, axis=1)
    ]
    same_beta_paired = same_beta.loc[same_beta.apply(_has_paired_alpha_fields, axis=1)]

    return pd.Series(
        {
            "alpha_rescue_rank": row.get("alpha_rescue_rank", ""),
            "candidate_id": _text(row.get("candidate_id")),
            "sequence_target_id": _text(row.get("sequence_target_id")),
            "viral_source_record": _text(row.get("viral_source_record")),
            "viral_reference": reference,
            "viral_epitope": epitope,
            "viral_antigen_species": antigen_species,
            "source_epitope_records": len(source_epitope),
            "source_epitope_paired_alpha_records": len(paired),
            "source_epitope_unique_paired_alphas": (
                paired.loc[:, ["cdr3a", "trav", "traj"]].drop_duplicates().shape[0]
            ),
            "same_beta_records": len(same_beta),
            "same_beta_paired_alpha_records": len(same_beta_paired),
            "exact_record_has_paired_alpha": exact_record_has_paired_alpha,
            "rescue_status": _deng_alpha_rescue_status(
                exact_record_has_paired_alpha,
                len(same_beta_paired),
                len(paired),
            ),
        }
    )


def _has_paired_alpha_fields(row: pd.Series | dict) -> bool:
    return all(_text(row.get(column)) for column in ("cdr3a", "trav", "traj"))


def _deng_alpha_rescue_status(
    exact_record_has_paired_alpha: bool,
    same_beta_paired_alpha_records: int,
    source_epitope_paired_alpha_records: int,
) -> str:
    if exact_record_has_paired_alpha:
        return "exact_record_paired"
    if same_beta_paired_alpha_records > 0:
        return "same_beta_pair_available"
    if source_epitope_paired_alpha_records > 0:
        return "same_epitope_only"
    return "beta_only_source_epitope"


def _add_row_match_counts(
    scored: pd.DataFrame,
    matches: pd.DataFrame,
    prefix: str,
) -> None:
    rows = matches.drop_duplicates(["sample_id", "_row_id"])
    _copy_grouped_sum(scored, rows, "templates", f"{prefix}_templates")
    _copy_grouped_size(scored, rows, f"{prefix}_rows")


def _copy_grouped_sum(
    scored: pd.DataFrame,
    rows: pd.DataFrame,
    source_column: str,
    target_column: str,
) -> None:
    if rows.empty:
        scored[target_column] = 0
        return

    grouped = rows.groupby("sample_id", sort=True)[source_column].sum()
    scored[target_column] = scored["sample_id"].map(grouped).fillna(0)


def _copy_grouped_size(
    scored: pd.DataFrame,
    rows: pd.DataFrame,
    target_column: str,
) -> None:
    if rows.empty:
        scored[target_column] = 0
        return

    grouped = rows.groupby("sample_id", sort=True).size()
    scored[target_column] = scored["sample_id"].map(grouped).fillna(0)


def _copy_grouped_nunique(
    scored: pd.DataFrame,
    rows: pd.DataFrame,
    source_column: str,
    target_column: str,
) -> None:
    if rows.empty:
        scored[target_column] = 0
        return

    grouped = rows.groupby("sample_id", sort=True)[source_column].nunique()
    scored[target_column] = scored["sample_id"].map(grouped).fillna(0)


def _add_fraction(
    burden: pd.DataFrame,
    numerator_column: str,
    denominator_column: str,
    target_column: str,
    scale: float = 1.0,
) -> None:
    numerator = pd.to_numeric(burden[numerator_column], errors="coerce").fillna(0)
    denominator = pd.to_numeric(burden[denominator_column], errors="coerce").fillna(0)
    burden[target_column] = 0.0
    nonzero = denominator.gt(0)
    burden.loc[nonzero, target_column] = numerator.loc[nonzero] / denominator.loc[nonzero] * scale


def _normalize_beta_keys(table: pd.DataFrame) -> None:
    table["cdr3b"] = table["cdr3b"].map(_text).map(normalize_cdr3)
    table["trbv"] = table["trbv"].map(_text).map(normalize_adaptive_tcr_gene)
    table["trbj"] = table["trbj"].map(_text).map(normalize_adaptive_tcr_gene)


def _positive_count(values: pd.Series) -> int:
    return int(pd.to_numeric(values, errors="coerce").fillna(0).gt(0).sum())


def _valid_md5(path: Path, expected: str) -> bool:
    if not path.exists():
        return False
    if not expected:
        return True
    return _md5(path) == expected


def _md5(path: Path) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _split_checksum(checksum: str) -> tuple[str, str]:
    if ":" not in checksum:
        return "", checksum
    kind, value = checksum.split(":", maxsplit=1)
    return kind, value


def _int(value: object) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return 0


def _float(value: object) -> float:
    if pd.isna(value):
        return 0.0
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return 0.0


def _text(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()


def _bool(value: object) -> bool:
    if isinstance(value, bool):
        return value
    return _text(value).lower() in {"1", "t", "true", "y", "yes"}
