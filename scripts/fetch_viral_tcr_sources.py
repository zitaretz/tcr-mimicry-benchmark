"""Fetch public pathogen TCR specificity sources."""

from __future__ import annotations

import argparse
import gzip
import shutil
from pathlib import Path
from urllib.parse import urlparse
from zipfile import ZipFile, is_zipfile

import requests

from tcrmimicry.io import read_table


def download_archive(url: str, path: Path, timeout: float = 60.0) -> None:
    """Download one source archive unless a valid copy already exists."""
    if path.exists() and is_zipfile(path):
        return

    response = requests.get(
        url,
        headers={"User-Agent": "tcr-mimicry-benchmark/0.1"},
        timeout=timeout,
    )
    response.raise_for_status()

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(response.content)

    if not is_zipfile(path):
        raise ValueError(f"Downloaded file is not a zip archive: {path}")


def extract_gzip_member(archive_path: Path, filename: str, out_path: Path) -> None:
    """Extract a gzipped table from a nested release archive."""
    if out_path.exists() and _is_readable_gzip(out_path):
        return

    with ZipFile(archive_path) as archive:
        members = [
            member
            for member in archive.namelist()
            if member == filename or member.endswith(f"/{filename}")
        ]

        if len(members) != 1:
            raise ValueError(
                f"Expected one {filename!r} member in {archive_path}, found {members}"
            )

        out_path.parent.mkdir(parents=True, exist_ok=True)
        with archive.open(members[0]) as source, out_path.open("wb") as target:
            shutil.copyfileobj(source, target)

    if not _is_readable_gzip(out_path):
        raise ValueError(f"Extracted file is not a readable gzip: {out_path}")


def fetch_sources(manifest_path: Path, raw_dir: Path) -> None:
    """Download and unpack auto-fetchable TCR source tables listed in a manifest."""
    manifest = read_table(manifest_path)
    if "enabled" not in manifest:
        manifest["enabled"] = True

    for row in manifest.itertuples(index=False):
        if not _is_enabled(row.enabled):
            continue
        if row.parser != "vdjdb":
            path = raw_dir / row.raw_filename
            if not path.exists():
                raise FileNotFoundError(
                    f"{row.parser} source {row.source_id} is manual; place it at {path}"
                )
            continue

        archive_name = Path(urlparse(row.url).path).name
        archive_path = raw_dir / archive_name
        download_archive(row.url, archive_path)
        extract_gzip_member(archive_path, row.raw_filename, raw_dir / row.raw_filename)


def _is_readable_gzip(path: Path) -> bool:
    try:
        with gzip.open(path, "rb") as handle:
            handle.read(1)
    except (EOFError, OSError):
        return False

    return True


def _is_enabled(value: object) -> bool:
    return str(value).strip().lower() not in {"", "0", "false", "no", "n"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/references/viral_tcr_sources.tsv"),
        help="TSV manifest of TCR sources to fetch.",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/viral"),
        help="Directory used to cache downloaded viral TCR sources.",
    )
    args = parser.parse_args()

    fetch_sources(args.manifest, args.raw_dir)


if __name__ == "__main__":
    main()
