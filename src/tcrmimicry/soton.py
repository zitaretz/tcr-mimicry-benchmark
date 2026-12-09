"""SOTON dMMR colorectal cancer VDJServer normalization helpers."""

from __future__ import annotations

from collections.abc import Iterable, Mapping

import pandas as pd

from tcrmimicry.mmrd_crc import (
    MMRD_CRC_BETA_MATCH_KEY_COLUMNS,
    build_mmrd_crc_beta_group_atlas,
    normalize_adaptive_tcr_gene,
)
from tcrmimicry.tcr import normalize_cdr3

SOTON_STUDY_ID = "SOTON_iSci_11311R1"

SOTON_TRB_SAMPLE_COLUMNS = (
    "sample_id",
    "patient_id",
    "repertoire_id",
    "sample_type",
    "tissue",
    "diagnosis",
    "disease_stage",
)

SOTON_TCRB_COLUMNS = (
    *SOTON_TRB_SAMPLE_COLUMNS,
    "cdr3b",
    "trbv",
    "trbj",
    "templates",
    "seq_reads",
    "productive_frequency",
)

SOTON_LS_VIRAL_OVERLAP_COLUMNS = (
    "sample_id",
    "patient_id",
    "sample_type",
    "tissue",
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
    "productive_frequency",
)

SOTON_LS_VIRAL_SUMMARY_COLUMNS = (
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
    "soton_beta_row_count",
    "soton_sample_count",
    "soton_patient_count",
    "soton_tumor_sample_count",
    "soton_normal_sample_count",
    "soton_templates",
    "soton_seq_reads",
    "soton_max_productive_frequency",
    "soton_sample_ids",
)

SOTON_SAMPLE_CONTEXT_COLUMNS = (
    *SOTON_TRB_SAMPLE_COLUMNS,
    "productive_beta_count",
    "productive_templates",
    "productive_seq_reads",
    "exact_ls_viral_overlap_count",
    "exact_ls_viral_beta_group_count",
    "exact_ls_viral_template_count",
    "exact_ls_viral_max_productive_frequency",
    "exact_ls_viral_epitope_ids",
    "exact_ls_viral_species",
)

SOTON_SAMPLE_TYPE_CONTEXT_COLUMNS = (
    "sample_type",
    "sample_count",
    "patient_count",
    "productive_beta_count",
    "productive_templates",
    "productive_seq_reads",
    "exact_ls_viral_hit_sample_count",
    "exact_ls_viral_hit_sample_fraction",
    "exact_ls_viral_overlap_count",
    "exact_ls_viral_beta_group_count",
    "exact_ls_viral_template_count",
    "exact_ls_viral_max_productive_frequency",
)


def build_soton_trb_sample_manifest(
    repertoires: Iterable[Mapping[str, object]],
) -> pd.DataFrame:
    """Build a sample manifest from SOTON VDJServer AIRR repertoire rows."""
    rows: list[dict[str, object]] = []
    for repertoire in repertoires:
        study = _first_mapping(repertoire.get("study"))
        if _text(study.get("study_id")) != SOTON_STUDY_ID:
            continue

        sample = _first_mapping(repertoire.get("sample"))
        pcr_target = _first_mapping(sample.get("pcr_target"))
        if _text(pcr_target.get("pcr_target_locus")).upper() != "TRB":
            continue

        subject = _first_mapping(repertoire.get("subject"))
        diagnosis = _first_mapping(subject.get("diagnosis"))
        tissue = _first_mapping(sample.get("tissue"))
        rows.append(
            {
                "sample_id": _text(sample.get("sample_id")),
                "patient_id": _text(subject.get("subject_id")),
                "repertoire_id": _text(repertoire.get("repertoire_id")),
                "sample_type": _normalize_soton_sample_type(
                    _text(sample.get("disease_state_sample"))
                ),
                "tissue": _text(tissue.get("label")),
                "diagnosis": _ontology_label(diagnosis.get("disease_diagnosis")),
                "disease_stage": _text(diagnosis.get("disease_stage")),
            }
        )

    if not rows:
        return pd.DataFrame(columns=SOTON_TRB_SAMPLE_COLUMNS)

    return (
        pd.DataFrame(rows, columns=SOTON_TRB_SAMPLE_COLUMNS)
        .loc[lambda df: df[["sample_id", "patient_id", "repertoire_id"]].ne("").all(axis=1)]
        .drop_duplicates("repertoire_id")
        .sort_values(["patient_id", "sample_type", "sample_id"])
        .reset_index(drop=True)
    )


def normalize_soton_airr_rearrangements(
    rearrangements: pd.DataFrame,
    sample_manifest: pd.DataFrame,
) -> pd.DataFrame:
    """Normalize public AIRR rearrangements for SOTON TRB repertoires."""
    if rearrangements.empty or sample_manifest.empty:
        return pd.DataFrame(columns=SOTON_TCRB_COLUMNS)

    sample_metadata = sample_manifest.loc[:, SOTON_TRB_SAMPLE_COLUMNS].drop_duplicates(
        "repertoire_id"
    )
    rows: list[dict[str, object]] = []
    for row in rearrangements.to_dict("records"):
        if not _bool(row.get("productive")):
            continue
        if _text(row.get("locus")).upper() != "TRB":
            continue

        cdr3b = normalize_cdr3(_text(row.get("junction_aa")))
        trbv = normalize_adaptive_tcr_gene(_first_gene_call(row.get("v_call")))
        trbj = normalize_adaptive_tcr_gene(_first_gene_call(row.get("j_call")))
        repertoire_id = _text(row.get("repertoire_id"))
        if not all((repertoire_id, cdr3b, trbv, trbj)):
            continue

        duplicate_count = _int(row.get("duplicate_count"))
        rows.append(
            {
                "repertoire_id": repertoire_id,
                "cdr3b": cdr3b,
                "trbv": trbv,
                "trbj": trbj,
                "templates": duplicate_count,
                "seq_reads": duplicate_count,
            }
        )

    tcrb = pd.DataFrame(
        rows,
        columns=("repertoire_id", "cdr3b", "trbv", "trbj", "templates", "seq_reads"),
    )
    if tcrb.empty:
        return pd.DataFrame(columns=SOTON_TCRB_COLUMNS)

    tcrb = (
        tcrb.groupby(["repertoire_id", *MMRD_CRC_BETA_MATCH_KEY_COLUMNS], as_index=False)
        .agg(templates=("templates", "sum"), seq_reads=("seq_reads", "sum"))
        .merge(sample_metadata, on="repertoire_id", how="inner")
    )
    totals = tcrb.groupby("sample_id")["templates"].transform("sum").where(lambda s: s.gt(0), 1)
    tcrb["productive_frequency"] = (tcrb["templates"] / totals).fillna(0.0)

    return (
        tcrb.loc[:, SOTON_TCRB_COLUMNS]
        .sort_values(["sample_id", "cdr3b", "trbv", "trbj"])
        .reset_index(drop=True)
    )


def build_soton_ls_viral_overlap(
    tcrb: pd.DataFrame,
    beta_groups: pd.DataFrame,
) -> pd.DataFrame:
    """Find exact SOTON dMMR CRC beta overlaps with recurrent LS beta groups."""
    tcrb = _normalize_soton_tcrb(tcrb)
    atlas = build_mmrd_crc_beta_group_atlas(beta_groups)
    if tcrb.empty or atlas.empty:
        return pd.DataFrame(columns=SOTON_LS_VIRAL_OVERLAP_COLUMNS)

    overlap = tcrb.merge(atlas, on=list(MMRD_CRC_BETA_MATCH_KEY_COLUMNS), how="inner")
    if overlap.empty:
        return pd.DataFrame(columns=SOTON_LS_VIRAL_OVERLAP_COLUMNS)

    return (
        overlap.loc[:, SOTON_LS_VIRAL_OVERLAP_COLUMNS]
        .sort_values(["sample_id", "epitope_id", "cdr3b", "trbv", "trbj"])
        .reset_index(drop=True)
    )


def build_soton_ls_viral_summary(
    beta_groups: pd.DataFrame,
    overlap: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize SOTON support for each recurrent LS beta group."""
    atlas = build_mmrd_crc_beta_group_atlas(beta_groups)
    if atlas.empty:
        return pd.DataFrame(columns=SOTON_LS_VIRAL_SUMMARY_COLUMNS)

    if overlap.empty:
        summary = atlas.assign(
            soton_beta_row_count=0,
            soton_sample_count=0,
            soton_patient_count=0,
            soton_tumor_sample_count=0,
            soton_normal_sample_count=0,
            soton_templates=0,
            soton_seq_reads=0,
            soton_max_productive_frequency=0.0,
            soton_sample_ids="",
        )
    else:
        grouped = (
            overlap.groupby("beta_group_id", as_index=False)
            .agg(
                soton_beta_row_count=("sample_id", "size"),
                soton_sample_count=("sample_id", "nunique"),
                soton_patient_count=("patient_id", "nunique"),
                soton_tumor_sample_count=("sample_type", _count_tumor),
                soton_normal_sample_count=("sample_type", _count_normal),
                soton_templates=("templates", "sum"),
                soton_seq_reads=("seq_reads", "sum"),
                soton_max_productive_frequency=("productive_frequency", "max"),
                soton_sample_ids=("sample_id", _join_unique),
            )
            .astype(
                {
                    "soton_beta_row_count": "int64",
                    "soton_sample_count": "int64",
                    "soton_patient_count": "int64",
                    "soton_tumor_sample_count": "int64",
                    "soton_normal_sample_count": "int64",
                    "soton_templates": "int64",
                    "soton_seq_reads": "int64",
                    "soton_max_productive_frequency": "float64",
                }
            )
        )
        summary = atlas.merge(grouped, on="beta_group_id", how="left")
        for column in (
            "soton_beta_row_count",
            "soton_sample_count",
            "soton_patient_count",
            "soton_tumor_sample_count",
            "soton_normal_sample_count",
            "soton_templates",
            "soton_seq_reads",
        ):
            summary[column] = summary[column].fillna(0).astype(int)
        summary["soton_max_productive_frequency"] = summary[
            "soton_max_productive_frequency"
        ].fillna(0.0)
        summary["soton_sample_ids"] = summary["soton_sample_ids"].fillna("")

    return (
        summary.loc[:, SOTON_LS_VIRAL_SUMMARY_COLUMNS]
        .sort_values(
            ["soton_patient_count", "soton_templates", "epitope_id", "cdr3b"],
            ascending=[False, False, True, True],
        )
        .reset_index(drop=True)
    )


def build_soton_sample_context(
    tcrb: pd.DataFrame,
    overlap: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize total productive SOTON material and exact hits per sample."""
    tcrb = _normalize_soton_tcrb(tcrb)
    if tcrb.empty:
        return pd.DataFrame(columns=SOTON_SAMPLE_CONTEXT_COLUMNS)

    context = (
        tcrb.groupby(list(SOTON_TRB_SAMPLE_COLUMNS), as_index=False)
        .agg(
            productive_beta_count=("cdr3b", "size"),
            productive_templates=("templates", "sum"),
            productive_seq_reads=("seq_reads", "sum"),
        )
        .astype(
            {
                "productive_beta_count": "int64",
                "productive_templates": "int64",
                "productive_seq_reads": "int64",
            }
        )
    )

    overlap_summary = _summarize_soton_sample_overlap(overlap)
    if overlap_summary.empty:
        context = context.assign(
            exact_ls_viral_overlap_count=0,
            exact_ls_viral_beta_group_count=0,
            exact_ls_viral_template_count=0,
            exact_ls_viral_max_productive_frequency=0.0,
            exact_ls_viral_epitope_ids="",
            exact_ls_viral_species="",
        )
    else:
        context = context.merge(overlap_summary, on="sample_id", how="left")
        for column in (
            "exact_ls_viral_overlap_count",
            "exact_ls_viral_beta_group_count",
            "exact_ls_viral_template_count",
        ):
            context[column] = context[column].fillna(0).astype(int)
        context["exact_ls_viral_max_productive_frequency"] = context[
            "exact_ls_viral_max_productive_frequency"
        ].fillna(0.0)
        for column in ("exact_ls_viral_epitope_ids", "exact_ls_viral_species"):
            context[column] = context[column].fillna("")

    return (
        context.loc[:, SOTON_SAMPLE_CONTEXT_COLUMNS]
        .sort_values(["patient_id", "sample_type", "sample_id"])
        .reset_index(drop=True)
    )


def build_soton_sample_type_context(sample_context: pd.DataFrame) -> pd.DataFrame:
    """Summarize SOTON exact-hit denominators by tumor/normal sample type."""
    if sample_context.empty:
        return pd.DataFrame(columns=SOTON_SAMPLE_TYPE_CONTEXT_COLUMNS)

    context = sample_context.loc[:, SOTON_SAMPLE_CONTEXT_COLUMNS].copy()
    context["sample_type"] = context["sample_type"].map(_normalize_soton_sample_type)
    for column in (
        "productive_beta_count",
        "productive_templates",
        "productive_seq_reads",
        "exact_ls_viral_overlap_count",
        "exact_ls_viral_beta_group_count",
        "exact_ls_viral_template_count",
    ):
        context[column] = pd.to_numeric(context[column], errors="coerce").fillna(0).astype(int)
    context["exact_ls_viral_max_productive_frequency"] = pd.to_numeric(
        context["exact_ls_viral_max_productive_frequency"],
        errors="coerce",
    ).fillna(0.0)

    summary = (
        context.groupby("sample_type", as_index=False)
        .agg(
            sample_count=("sample_id", "nunique"),
            patient_count=("patient_id", "nunique"),
            productive_beta_count=("productive_beta_count", "sum"),
            productive_templates=("productive_templates", "sum"),
            productive_seq_reads=("productive_seq_reads", "sum"),
            exact_ls_viral_hit_sample_count=(
                "exact_ls_viral_overlap_count",
                lambda counts: int(counts.gt(0).sum()),
            ),
            exact_ls_viral_overlap_count=("exact_ls_viral_overlap_count", "sum"),
            exact_ls_viral_beta_group_count=("exact_ls_viral_beta_group_count", "sum"),
            exact_ls_viral_template_count=("exact_ls_viral_template_count", "sum"),
            exact_ls_viral_max_productive_frequency=(
                "exact_ls_viral_max_productive_frequency",
                "max",
            ),
        )
        .astype(
            {
                "sample_count": "int64",
                "patient_count": "int64",
                "productive_beta_count": "int64",
                "productive_templates": "int64",
                "productive_seq_reads": "int64",
                "exact_ls_viral_hit_sample_count": "int64",
                "exact_ls_viral_overlap_count": "int64",
                "exact_ls_viral_beta_group_count": "int64",
                "exact_ls_viral_template_count": "int64",
            }
        )
    )
    summary["exact_ls_viral_hit_sample_fraction"] = (
        summary["exact_ls_viral_hit_sample_count"] / summary["sample_count"]
    ).fillna(0.0)
    summary["_sample_type_order"] = (
        summary["sample_type"].map({"normal": 0, "tumor": 1}).fillna(99).astype(int)
    )

    return (
        summary.loc[:, [*SOTON_SAMPLE_TYPE_CONTEXT_COLUMNS, "_sample_type_order"]]
        .sort_values(["_sample_type_order", "sample_type"])
        .drop(columns="_sample_type_order")
        .reset_index(drop=True)
    )


def _normalize_soton_tcrb(tcrb: pd.DataFrame) -> pd.DataFrame:
    if tcrb.empty:
        return pd.DataFrame(columns=SOTON_TCRB_COLUMNS)

    table = tcrb.loc[:, SOTON_TCRB_COLUMNS].copy()
    for column in SOTON_TRB_SAMPLE_COLUMNS:
        table[column] = table[column].map(_text)
    table["sample_type"] = table["sample_type"].map(_normalize_soton_sample_type)
    table["cdr3b"] = table["cdr3b"].map(lambda value: normalize_cdr3(_text(value)))
    table["trbv"] = table["trbv"].map(normalize_adaptive_tcr_gene)
    table["trbj"] = table["trbj"].map(normalize_adaptive_tcr_gene)
    for column in ("templates", "seq_reads"):
        table[column] = pd.to_numeric(table[column], errors="coerce").fillna(0).astype(int)
    table["productive_frequency"] = pd.to_numeric(
        table["productive_frequency"], errors="coerce"
    ).fillna(0.0)

    required = (
        "sample_id",
        "patient_id",
        "repertoire_id",
        "sample_type",
        "cdr3b",
        "trbv",
        "trbj",
    )
    return table.loc[table.loc[:, required].ne("").all(axis=1)].reset_index(drop=True)


def _summarize_soton_sample_overlap(overlap: pd.DataFrame) -> pd.DataFrame:
    if overlap.empty:
        return pd.DataFrame(columns=SOTON_SAMPLE_CONTEXT_COLUMNS)

    table = overlap.loc[:, SOTON_LS_VIRAL_OVERLAP_COLUMNS].copy()
    table["sample_id"] = table["sample_id"].map(_text)
    table["beta_group_id"] = table["beta_group_id"].map(_text)
    table["epitope_id"] = table["epitope_id"].map(_text)
    table["best_viral_antigen_species"] = table["best_viral_antigen_species"].map(_text)
    table["templates"] = pd.to_numeric(
        table["templates"],
        errors="coerce",
    ).fillna(0).astype(int)
    table["productive_frequency"] = pd.to_numeric(
        table["productive_frequency"],
        errors="coerce",
    ).fillna(0.0)

    table = table.loc[table["sample_id"].ne("")]
    if table.empty:
        return pd.DataFrame(columns=SOTON_SAMPLE_CONTEXT_COLUMNS)

    return (
        table.groupby("sample_id", as_index=False)
        .agg(
            exact_ls_viral_overlap_count=("sample_id", "size"),
            exact_ls_viral_beta_group_count=("beta_group_id", "nunique"),
            exact_ls_viral_template_count=("templates", "sum"),
            exact_ls_viral_max_productive_frequency=("productive_frequency", "max"),
            exact_ls_viral_epitope_ids=("epitope_id", _join_unique),
            exact_ls_viral_species=("best_viral_antigen_species", _join_unique),
        )
        .astype(
            {
                "exact_ls_viral_overlap_count": "int64",
                "exact_ls_viral_beta_group_count": "int64",
                "exact_ls_viral_template_count": "int64",
                "exact_ls_viral_max_productive_frequency": "float64",
            }
        )
    )


def _first_gene_call(value: object) -> str:
    return _text(value).split(",", maxsplit=1)[0].split("*", maxsplit=1)[0]


def _first_mapping(value: object) -> Mapping[str, object]:
    if isinstance(value, list):
        value = value[0] if value else {}
    return value if isinstance(value, Mapping) else {}


def _normalize_soton_sample_type(value: object) -> str:
    text = _text(value).lower()
    if text in {"tumor", "tumour"}:
        return "tumor"
    return text


def _ontology_label(value: object) -> str:
    mapping = _first_mapping(value)
    return _text(mapping.get("label")) or _text(value)


def _count_tumor(values: pd.Series) -> int:
    return int(values.map(_normalize_soton_sample_type).eq("tumor").sum())


def _count_normal(values: pd.Series) -> int:
    return int(values.map(_normalize_soton_sample_type).eq("normal").sum())


def _join_unique(values: pd.Series) -> str:
    return ",".join(sorted(values.dropna().map(str).unique()))


def _bool(value: object) -> bool:
    if isinstance(value, bool):
        return value
    return _text(value).lower() in {"true", "1", "yes"}


def _int(value: object) -> int:
    if not _text(value):
        return 0
    return int(float(value))


def _text(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()
