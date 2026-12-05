"""Download public GSE222011 autogene-cevumeran TCR contig CSVs."""

from __future__ import annotations

import argparse
from pathlib import Path

import requests

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import build_pdac_vaccine_tcr_sample_manifest


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sample-access",
        type=Path,
        default=Path("results/tables/pdac_vaccine_geo_sample_access.tsv"),
        help="Parsed public GSE222011 sample-access table.",
    )
    parser.add_argument(
        "--supplementary-files",
        type=Path,
        default=Path("results/tables/pdac_vaccine_geo_supplementary_files.tsv"),
        help="Parsed public GSE222011 supplementary-file table.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("data/raw/geo/pdac_vaccine/supplementary"),
        help="Directory that will receive public TCR contig CSVs.",
    )
    args = parser.parse_args()

    sample_manifest = build_pdac_vaccine_tcr_sample_manifest(
        read_table(args.sample_access)
    )
    files = read_table(args.supplementary_files)
    file_urls = files.drop_duplicates("filename").set_index("filename")["url"]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    for sample in sample_manifest.to_dict("records"):
        filename = sample["contigs_file"]
        url = file_urls[filename].replace(
            "ftp://ftp.ncbi.nlm.nih.gov",
            "https://ftp.ncbi.nlm.nih.gov",
        )
        _download(url, args.out_dir / filename)


def _download(url: str, out: Path) -> None:
    if out.exists():
        return

    with requests.get(url, stream=True, timeout=60) as response:
        response.raise_for_status()
        with out.open("wb") as handle:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    handle.write(chunk)


if __name__ == "__main__":
    main()
