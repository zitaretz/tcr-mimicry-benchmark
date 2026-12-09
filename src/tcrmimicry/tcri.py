"""TCRi ICB dataset and Zenodo archive inventory helpers."""

from __future__ import annotations

import tarfile
from collections.abc import Mapping
from pathlib import Path

import pandas as pd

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
    ].copy()
    if candidates.empty:
        return pd.DataFrame(columns=TCRI_NSCLC_CANDIDATE_FILE_COLUMNS)

    candidates = candidates.sort_values(
        ["nsclc_candidate_score", "size_bytes", "member_path"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    candidates["priority_rank"] = range(1, len(candidates) + 1)
    return candidates.loc[:, TCRI_NSCLC_CANDIDATE_FILE_COLUMNS]


def _path_feature_hits(path: str) -> dict[str, bool]:
    text = path.lower()
    return {
        "gse176022_hint": "gse176022" in text,
        "caushi_hint": "caushi" in text or "causchi" in text,
        "mana_hint": "mana" in text or "mpr" in text or "neoantigen" in text,
        "vira_hint": "vira" in text or "viral" in text,
        "h5ad_hint": text.endswith(".h5ad"),
        "figure4_hint": "figure4" in text or "fig4" in text,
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


def _int(value: object) -> int:
    if not _text(value):
        return 0
    return int(float(value))


def _text(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()
