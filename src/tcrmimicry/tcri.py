"""TCRi ICB dataset and Zenodo archive inventory helpers."""

from __future__ import annotations

import json
import re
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

TCRI_FIGURE4_CLONOTYPE_COLUMNS = (
    "source_member",
    "row_id",
    "patient_id",
    "cdr3_beta",
    "specificity",
    "specificity_group",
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


def _int(value: object) -> int:
    if not _text(value):
        return 0
    return int(float(value))


def _text(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()
