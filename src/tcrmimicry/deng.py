"""Deng/Vilar Lynch syndrome bulk TCRseq archive helpers."""

from __future__ import annotations

import hashlib
import re
import zipfile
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
