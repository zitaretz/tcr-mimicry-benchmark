"""Download the public GSE164522 colorectal cancer processed VDJ table."""

from __future__ import annotations

import argparse
from pathlib import Path

import requests

GSE164522_VDJ_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164522/suppl/"
    "GSE164522_vdj_final.csv.gz"
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--url",
        default=GSE164522_VDJ_URL,
        help="NCBI GEO URL for the public GSE164522 final VDJ CSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/raw/geo/crc_gse164522/GSE164522_vdj_final.csv.gz"),
        help="Output path for the downloaded GSE164522 VDJ CSV.GZ.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    response = requests.get(args.url, timeout=60)
    response.raise_for_status()
    args.out.write_bytes(response.content)


if __name__ == "__main__":
    main()
