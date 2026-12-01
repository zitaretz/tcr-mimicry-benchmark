"""Fetch and normalize Deng/Vilar sample metadata from Supplementary Data 12."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import (
    DENG_SAMPLE_METADATA_URL,
    download_archive,
    normalize_deng_sample_metadata,
    read_deng_sample_metadata_workbook,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--url",
        default=DENG_SAMPLE_METADATA_URL,
        help="Springer static URL for Deng/Vilar Supplementary Data 12.",
    )
    parser.add_argument(
        "--workbook-out",
        type=Path,
        default=Path("data/raw/deng_2026/supplementary_data_12.xlsx"),
        help="Output path for the cached Supplementary Data 12 workbook.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/deng_sample_metadata.tsv"),
        help="Output TSV path for normalized sample metadata.",
    )
    args = parser.parse_args()

    download_archive(args.url, args.workbook_out)
    metadata = normalize_deng_sample_metadata(
        read_deng_sample_metadata_workbook(args.workbook_out)
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    metadata.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
