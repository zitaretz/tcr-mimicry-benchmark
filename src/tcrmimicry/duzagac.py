"""Duzagac single-cell TCR ingest helpers."""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from tcrmimicry.ls_supplements import normalize_epitope_id
from tcrmimicry.tcr import normalize_cdr3, normalize_tcr_gene

DUZAGAC_SCRNA_SERIES = "GSE313248"
DUZAGAC_SCTCR_SERIES = "GSE313246"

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


def _top_clonotype_cell_fraction(pairs: pd.DataFrame) -> float:
    if pairs.empty:
        return 0.0
    return _top_clonotype_cell_count(pairs) / len(pairs)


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


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
