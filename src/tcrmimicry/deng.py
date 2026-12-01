"""Deng/Vilar Lynch syndrome bulk TCRseq archive helpers."""

from __future__ import annotations

import hashlib
import re
import zipfile
from collections.abc import Iterable
from pathlib import Path

import pandas as pd
import requests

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
        atlas["beta_group_id"].ne("")
        & atlas.loc[:, DENG_BETA_MATCH_KEY_COLUMNS].ne("").all(axis=1)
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
    reference = reference.loc[
        reference.loc[:, DENG_BETA_MATCH_KEY_COLUMNS].ne("").all(axis=1)
    ]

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


def _score_deng_beta_chunk(
    chunk: pd.DataFrame,
    beta_atlas: pd.DataFrame,
    viral_beta_reference: pd.DataFrame | None,
) -> pd.DataFrame:
    normalized = chunk.reset_index(drop=True).reset_index(names="_row_id").copy()
    normalized["sample_id"] = normalized["sample_id"].map(_text)
    _normalize_beta_keys(normalized)
    for column in ("templates", "seq_reads"):
        normalized[column] = pd.to_numeric(
            normalized[column],
            errors="coerce",
        ).fillna(0)

    scored = (
        normalized.groupby("sample_id", sort=True)
        .agg(
            productive_beta_rows=("_row_id", "size"),
            productive_templates=("templates", "sum"),
            productive_seq_reads=("seq_reads", "sum"),
        )
        .reset_index()
    )

    atlas_matches = normalized.merge(
        beta_atlas,
        on=list(DENG_BETA_MATCH_KEY_COLUMNS),
        how="inner",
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


def _combine_deng_beta_scores(left: pd.DataFrame, right: pd.DataFrame) -> pd.DataFrame:
    return (
        pd.concat([left, right], ignore_index=True)
        .groupby("sample_id", sort=True, as_index=False)[
            list(_DENG_BETA_ATLAS_COUNT_COLUMNS)
        ]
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
    burden.loc[nonzero, target_column] = (
        numerator.loc[nonzero] / denominator.loc[nonzero] * scale
    )


def _normalize_beta_keys(table: pd.DataFrame) -> None:
    table["cdr3b"] = table["cdr3b"].map(_text).map(normalize_cdr3)
    table["trbv"] = table["trbv"].map(_text).map(normalize_adaptive_tcr_gene)
    table["trbj"] = table["trbj"].map(_text).map(normalize_adaptive_tcr_gene)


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
