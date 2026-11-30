"""Fetch Deng/Vilar Lynch syndrome bulk TCRseq archive metadata and data."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import build_zenodo_file_manifest, download_archive, fetch_zenodo_record
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--record-id",
        type=int,
        default=13141052,
        help="Zenodo record ID for the Deng/Vilar LS bulk TCRseq archive.",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/references/deng_zenodo.tsv"),
        help="Output Zenodo file manifest TSV.",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/deng_2025"),
        help="Directory for the cached Deng/Vilar ZIP archive.",
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Download the 3.55 GB Zenodo ZIP after writing the manifest.",
    )
    args = parser.parse_args()

    record = fetch_zenodo_record(args.record_id)
    manifest = build_zenodo_file_manifest(record)
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(args.manifest, sep="\t", index=False)

    if not args.download:
        return

    manifest = read_table(args.manifest)
    for row in manifest.itertuples(index=False):
        download_archive(
            row.url,
            args.raw_dir / row.file_key,
            checksum_md5=row.checksum_md5,
        )


if __name__ == "__main__":
    main()
