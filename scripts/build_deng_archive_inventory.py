"""Inspect the Deng/Vilar bulk TCRseq ZIP archive."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import build_archive_file_inventory, build_sample_inventory


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--archive",
        type=Path,
        default=Path("data/raw/deng_2025/AB-TCR_ALL_277_samples.zip"),
        help="Cached Deng/Vilar Zenodo ZIP archive.",
    )
    parser.add_argument(
        "--archive-files-out",
        type=Path,
        default=Path("results/tables/deng_archive_files.tsv"),
        help="Output archive-member inventory TSV.",
    )
    parser.add_argument(
        "--samples-out",
        type=Path,
        default=Path("data/processed/deng_samples.tsv"),
        help="Output one-row-per-sample inventory TSV.",
    )
    args = parser.parse_args()

    archive_files = build_archive_file_inventory(args.archive)
    samples = build_sample_inventory(archive_files)

    args.archive_files_out.parent.mkdir(parents=True, exist_ok=True)
    archive_files.to_csv(args.archive_files_out, sep="\t", index=False)

    args.samples_out.parent.mkdir(parents=True, exist_ok=True)
    samples.to_csv(args.samples_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
