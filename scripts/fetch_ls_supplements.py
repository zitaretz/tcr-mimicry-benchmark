"""Fetch and inspect Lynch syndrome article supplement workbooks."""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path

import requests

from tcrmimicry.io import read_table
from tcrmimicry.supplements import inspect_workbooks, write_supplement_inventory

PMC_S3_BASE_URL = "https://pmc-oa-opendata.s3.amazonaws.com"


def _looks_like_workbook(path: Path, content: bytes) -> bool:
    return path.suffix != ".xlsx" or content.startswith(b"PK")


def pmc_s3_url(prefix: str, filename: str) -> str:
    """Build a public PMC article-dataset URL for one media file."""
    return f"{PMC_S3_BASE_URL}/{prefix}/{filename}"


def download_file(
    url: str,
    path: Path,
    fallback_urls: Sequence[str] = (),
    timeout: float = 30.0,
) -> None:
    """Download one supplement file unless a valid copy already exists."""
    if path.exists() and _looks_like_workbook(path, path.read_bytes()):
        return

    attempted_urls = (url, *fallback_urls)
    errors = []
    for source_url in attempted_urls:
        try:
            response = requests.get(
                source_url,
                headers={"User-Agent": "tcr-mimicry-benchmark/0.1"},
                timeout=timeout,
            )
            response.raise_for_status()
        except requests.RequestException as error:
            errors.append(f"{source_url}: {error}")
            continue

        content = response.content
        if not _looks_like_workbook(path, content):
            errors.append(f"{source_url}: response was not an XLSX workbook")
            continue

        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
        return

    raise ValueError(f"None of {attempted_urls} returned an XLSX workbook: {errors}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/references/ls_supplements.tsv"),
        help="TSV manifest of supplement workbooks to fetch.",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/supplements/duzagac_2026"),
        help="Directory used to cache downloaded supplement workbooks.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/tables"),
        help="Directory for parsed inventory tables.",
    )
    parser.add_argument(
        "--pmc-s3-prefix",
        default="PMC13710556.1",
        help="PMC open-data article prefix used if direct supplement links are blocked.",
    )
    args = parser.parse_args()

    manifest = read_table(args.manifest)

    for row in manifest.itertuples(index=False):
        fallback_url = pmc_s3_url(args.pmc_s3_prefix, row.filename)
        download_file(row.url, args.raw_dir / row.filename, fallback_urls=[fallback_url])

    files, sheets = inspect_workbooks(manifest, args.raw_dir)
    write_supplement_inventory(files, sheets, args.out_dir, prefix="ls_supplement")


if __name__ == "__main__":
    main()

