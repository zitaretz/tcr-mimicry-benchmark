"""Fetch the public TCRi Zenodo file manifest."""

from __future__ import annotations

import argparse
from pathlib import Path

import requests

from tcrmimicry.tcri import (
    TCRI_ZENODO_RECORD_API,
    build_tcri_zenodo_file_manifest,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--record-api",
        default=TCRI_ZENODO_RECORD_API,
        help="Zenodo record API URL for the TCRi deposit.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/references/tcri_zenodo_files.tsv"),
        help="Output TCRi Zenodo file manifest TSV.",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=30.0,
        help="HTTP timeout in seconds.",
    )
    args = parser.parse_args()

    response = requests.get(args.record_api, timeout=args.timeout)
    response.raise_for_status()

    manifest = build_tcri_zenodo_file_manifest(response.json())

    args.out.parent.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
