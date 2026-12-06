"""MMRd colorectal cancer TCR-beta normalization and overlap helpers."""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

import pandas as pd

from tcrmimicry.io import read_table
from tcrmimicry.tcr import normalize_cdr3, normalize_tcr_gene

MMRD_CRC_TCR_BETA_COLUMNS = (
    "sample_id",
    "cdr3b",
    "trbv",
    "trbj",
    "templates",
    "seq_reads",
    "frequency",
    "productive_frequency",
)

MMRD_CRC_BETA_MATCH_KEY_COLUMNS = ("cdr3b", "trbv", "trbj")

MMRD_CRC_IMMUNEACCESS_PROJECT_ID = "5058a0bd-bd73-4db5-b94b-b90dc2a09ba9"

MMRD_CRC_IMMUNEACCESS_SAMPLE_NAMES = (
    "15_Primary_Tumor",
    "16_Primary_Tumor",
    "19_Primary_Tumor",
)

MMRD_CRC_IMMUNEACCESS_SAMPLE_COLUMNS = (
    "sample_id",
    "immuneaccess_sample_id",
    "sequence_result_id",
    "export_sample_name",
    "project_id",
    "project_name",
    "species",
    "locus",
    "hla_a",
    "hla_b",
    "hla_c",
    "tags",
)

MMRD_CRC_BETA_GROUP_OVERLAP_COLUMNS = (
    "sample_id",
    "beta_group_id",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "best_viral_antigen_species",
    "best_viral_epitope",
    "templates",
    "seq_reads",
    "frequency",
    "productive_frequency",
)

MMRD_CRC_BETA_GROUP_SUMMARY_COLUMNS = (
    "beta_group_id",
    "epitope_id",
    "hla",
    "cdr3b",
    "trbv",
    "trbj",
    "has_viral_neighbor",
    "has_exact_viral_cdr3b_reuse",
    "best_viral_antigen_species",
    "best_viral_epitope",
    "mmrd_crc_beta_row_count",
    "mmrd_crc_sample_count",
    "mmrd_crc_templates",
    "mmrd_crc_seq_reads",
    "mmrd_crc_max_frequency",
    "mmrd_crc_sample_ids",
)


def normalize_immuneaccess_tcrb(sample_id: str, table: pd.DataFrame) -> pd.DataFrame:
    """Normalize one immuneACCESS or immunoSEQ TCRB export."""
    if table.empty:
        return pd.DataFrame(columns=MMRD_CRC_TCR_BETA_COLUMNS)

    rows = []
    for row in table.to_dict("records"):
        if not _is_productive(row):
            continue

        cdr3b = _first_text(row, ("amino_acid", "aminoAcid", "cdr3b", "cdr3"))
        trbv = _first_text(row, ("v_gene", "vGeneName", "v_resolved", "vGene", "trbv"))
        trbj = _first_text(row, ("j_gene", "jGeneName", "j_resolved", "jGene", "trbj"))
        if not cdr3b or not trbv or not trbj:
            continue

        rows.append(
            {
                "sample_id": sample_id,
                "cdr3b": normalize_cdr3(cdr3b),
                "trbv": normalize_adaptive_tcr_gene(trbv),
                "trbj": normalize_adaptive_tcr_gene(trbj),
                "templates": _first_int(row, ("templates", "productiveTemplates")),
                "seq_reads": _first_int(row, ("seq_reads", "reads", "nucleotideCount")),
                "frequency": _first_float(row, ("frequency", "cloneFraction")),
                "productive_frequency": _first_float(
                    row,
                    ("productive_frequency", "productiveFrequency", "frequency", "cloneFraction"),
                ),
            }
        )

    normalized = pd.DataFrame(rows, columns=MMRD_CRC_TCR_BETA_COLUMNS)
    if normalized.empty:
        return normalized

    return (
        normalized.groupby(["sample_id", *MMRD_CRC_BETA_MATCH_KEY_COLUMNS], as_index=False)
        .agg(
            templates=("templates", "sum"),
            seq_reads=("seq_reads", "sum"),
            frequency=("frequency", "max"),
            productive_frequency=("productive_frequency", "max"),
        )
        .sort_values(["sample_id", "cdr3b", "trbv", "trbj"])
        .reset_index(drop=True)
    )


def normalize_immuneaccess_tcrb_files(paths: Iterable[Path]) -> pd.DataFrame:
    """Normalize many downloaded immuneACCESS sample TSVs."""
    frames = []
    for path in sorted(paths):
        sample_id = path.name.removesuffix(".tsv.gz").removesuffix(".tsv")
        frames.append(normalize_immuneaccess_tcrb(sample_id, read_table(path)))

    if not frames:
        return pd.DataFrame(columns=MMRD_CRC_TCR_BETA_COLUMNS)

    return pd.concat(frames, ignore_index=True).loc[:, MMRD_CRC_TCR_BETA_COLUMNS]


def build_mmrd_crc_immuneaccess_sample_manifest(
    browse_samples: Iterable[Mapping[str, object]],
    sample_names: Sequence[str] = MMRD_CRC_IMMUNEACCESS_SAMPLE_NAMES,
    project_id: str = MMRD_CRC_IMMUNEACCESS_PROJECT_ID,
) -> pd.DataFrame:
    """Build the public Diaz primary-tumour manifest from immuneACCESS browse rows."""
    selected_names = set(sample_names)
    rows = []
    for sample in browse_samples:
        projects = _as_mappings(sample.get("projects"))
        matching_projects = [
            project for project in projects if _text(project.get("id")) == project_id
        ]
        sample_name = _text(sample.get("displayName"))
        if not matching_projects or sample_name not in selected_names:
            continue

        browse_project = matching_projects[0]
        tags = _as_text_list(browse_project.get("tags"))
        rows.append(
            {
                "sample_id": sample_name,
                "immuneaccess_sample_id": _text(sample.get("id")),
                "sequence_result_id": _text(sample.get("sequenceResultId")),
                "export_sample_name": _text(sample.get("name")),
                "project_id": _text(browse_project.get("id")) or project_id,
                "project_name": _text(browse_project.get("name")),
                "species": _text(sample.get("species")),
                "locus": _text(sample.get("locus")),
                "hla_a": _join_tags(tags, "HLA-A"),
                "hla_b": _join_tags(tags, "HLA-B"),
                "hla_c": _join_tags(tags, "HLA-C"),
                "tags": ";".join(tags),
            }
        )

    if not rows:
        return pd.DataFrame(columns=MMRD_CRC_IMMUNEACCESS_SAMPLE_COLUMNS)

    return (
        pd.DataFrame(rows, columns=MMRD_CRC_IMMUNEACCESS_SAMPLE_COLUMNS)
        .sort_values("sample_id")
        .reset_index(drop=True)
    )


def build_mmrd_crc_beta_group_overlap(
    tcrb: pd.DataFrame,
    beta_groups: pd.DataFrame,
) -> pd.DataFrame:
    """Find exact CDR3-beta/V/J overlaps between MMRd CRC and LS beta groups."""
    if tcrb.empty or beta_groups.empty:
        return pd.DataFrame(columns=MMRD_CRC_BETA_GROUP_OVERLAP_COLUMNS)

    tumor = _normalize_tcrb(tcrb)
    atlas = build_mmrd_crc_beta_group_atlas(beta_groups)
    if tumor.empty or atlas.empty:
        return pd.DataFrame(columns=MMRD_CRC_BETA_GROUP_OVERLAP_COLUMNS)

    overlap = tumor.merge(atlas, on=list(MMRD_CRC_BETA_MATCH_KEY_COLUMNS), how="inner")
    if overlap.empty:
        return pd.DataFrame(columns=MMRD_CRC_BETA_GROUP_OVERLAP_COLUMNS)

    return (
        overlap.loc[:, MMRD_CRC_BETA_GROUP_OVERLAP_COLUMNS]
        .sort_values(["sample_id", "epitope_id", "cdr3b", "trbv", "trbj"])
        .reset_index(drop=True)
    )


def build_mmrd_crc_beta_group_summary(
    beta_groups: pd.DataFrame,
    overlap: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize external MMRd CRC sample hits for each recurrent LS beta group."""
    atlas = build_mmrd_crc_beta_group_atlas(beta_groups)
    if atlas.empty:
        return pd.DataFrame(columns=MMRD_CRC_BETA_GROUP_SUMMARY_COLUMNS)

    if overlap.empty:
        summary = atlas.assign(
            mmrd_crc_beta_row_count=0,
            mmrd_crc_sample_count=0,
            mmrd_crc_templates=0,
            mmrd_crc_seq_reads=0,
            mmrd_crc_max_frequency=0.0,
            mmrd_crc_sample_ids="",
        )
    else:
        grouped = (
            overlap.groupby("beta_group_id", as_index=False)
            .agg(
                mmrd_crc_beta_row_count=("sample_id", "size"),
                mmrd_crc_sample_count=("sample_id", "nunique"),
                mmrd_crc_templates=("templates", "sum"),
                mmrd_crc_seq_reads=("seq_reads", "sum"),
                mmrd_crc_max_frequency=("productive_frequency", "max"),
                mmrd_crc_sample_ids=("sample_id", _join_unique),
            )
            .astype(
                {
                    "mmrd_crc_beta_row_count": "int64",
                    "mmrd_crc_sample_count": "int64",
                    "mmrd_crc_templates": "int64",
                    "mmrd_crc_seq_reads": "int64",
                    "mmrd_crc_max_frequency": "float64",
                }
            )
        )
        summary = atlas.merge(grouped, on="beta_group_id", how="left")
        for column in (
            "mmrd_crc_beta_row_count",
            "mmrd_crc_sample_count",
            "mmrd_crc_templates",
            "mmrd_crc_seq_reads",
        ):
            summary[column] = summary[column].fillna(0).astype(int)
        summary["mmrd_crc_max_frequency"] = summary["mmrd_crc_max_frequency"].fillna(0.0)
        summary["mmrd_crc_sample_ids"] = summary["mmrd_crc_sample_ids"].fillna("")

    return (
        summary.loc[:, MMRD_CRC_BETA_GROUP_SUMMARY_COLUMNS]
        .sort_values(
            ["mmrd_crc_sample_count", "mmrd_crc_templates", "epitope_id", "cdr3b"],
            ascending=[False, False, True, True],
        )
        .reset_index(drop=True)
    )


def build_mmrd_crc_beta_group_atlas(beta_groups: pd.DataFrame) -> pd.DataFrame:
    """Build exact CDR3-beta/V/J keys from recurrent LS beta groups."""
    if beta_groups.empty:
        return pd.DataFrame(
            columns=MMRD_CRC_BETA_GROUP_SUMMARY_COLUMNS[:10],
        )

    atlas = beta_groups.loc[:, MMRD_CRC_BETA_GROUP_SUMMARY_COLUMNS[:10]].copy()
    _normalize_beta_keys(atlas)
    for column in ("beta_group_id", "epitope_id", "hla"):
        atlas[column] = atlas[column].map(_text)
    for column in ("has_viral_neighbor", "has_exact_viral_cdr3b_reuse"):
        atlas[column] = atlas[column].map(_bool)

    atlas = atlas.loc[
        atlas["beta_group_id"].ne("")
        & atlas.loc[:, MMRD_CRC_BETA_MATCH_KEY_COLUMNS].ne("").all(axis=1)
    ]
    return atlas.drop_duplicates().reset_index(drop=True)


def normalize_adaptive_tcr_gene(value: object) -> str:
    """Normalize Adaptive TCRBV/TCRBJ gene strings to TRBV/TRBJ style."""
    normalized = normalize_tcr_gene(_text(value))
    return re.sub(r"(?<=\D)0+(?=\d)", "", normalized)


def _normalize_tcrb(tcrb: pd.DataFrame) -> pd.DataFrame:
    table = tcrb.loc[:, MMRD_CRC_TCR_BETA_COLUMNS].copy()
    table["sample_id"] = table["sample_id"].map(_text)
    _normalize_beta_keys(table)
    table = table.loc[
        table["sample_id"].ne("")
        & table.loc[:, MMRD_CRC_BETA_MATCH_KEY_COLUMNS].ne("").all(axis=1)
    ].copy()
    for column in ("templates", "seq_reads"):
        table[column] = pd.to_numeric(table[column], errors="coerce").fillna(0).astype(int)
    for column in ("frequency", "productive_frequency"):
        table[column] = pd.to_numeric(table[column], errors="coerce").fillna(0.0)
    return table


def _normalize_beta_keys(table: pd.DataFrame) -> None:
    table["cdr3b"] = table["cdr3b"].map(lambda value: normalize_cdr3(_text(value)))
    table["trbv"] = table["trbv"].map(normalize_adaptive_tcr_gene)
    table["trbj"] = table["trbj"].map(normalize_adaptive_tcr_gene)


def _is_productive(row: dict[str, object]) -> bool:
    status = _first_text(row, ("frame_type", "sequenceStatus", "productive"))
    if not status:
        return True
    return status.strip().lower() in {"in", "productive", "true", "yes", "1"}


def _first_text(row: dict[str, object], names: Iterable[str]) -> str:
    for name in names:
        text = _text(row.get(name))
        if text:
            return text
    return ""


def _first_int(row: dict[str, object], names: Iterable[str]) -> int:
    for name in names:
        value = row.get(name)
        if _text(value):
            return int(float(value))
    return 0


def _first_float(row: dict[str, object], names: Iterable[str]) -> float:
    for name in names:
        value = row.get(name)
        if _text(value):
            return float(value)
    return 0.0


def _join_unique(values: pd.Series) -> str:
    return ",".join(sorted(values.dropna().map(str).unique()))


def _join_tags(tags: Sequence[str], prefix: str) -> str:
    return ";".join(tag for tag in tags if tag.startswith(prefix))


def _as_mappings(value: object) -> list[Mapping[str, object]]:
    if not isinstance(value, list):
        return []
    return [item for item in value if isinstance(item, Mapping)]


def _as_text_list(value: object) -> list[str]:
    if not isinstance(value, list):
        return []
    return sorted(_text(item) for item in value if _text(item))


def _bool(value: object) -> bool:
    if isinstance(value, str):
        return value.strip().lower() in {"true", "1", "yes"}
    return bool(value)


def _text(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()
