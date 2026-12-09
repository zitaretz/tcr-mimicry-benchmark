"""Inspect a local TCRi Zenodo tarball for NSCLC MANA and viral files."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.tcri import (
    build_tcri_archive_inventory,
    build_tcri_nsclc_candidate_files,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--archive",
        type=Path,
        default=Path("data/raw/zenodo/tcri/21723747/tcri_deposit.tar.gz"),
        help="Cached TCRi Zenodo tarball.",
    )
    parser.add_argument(
        "--archive-files-out",
        type=Path,
        default=Path("results/tables/tcri_zenodo_archive_files.tsv"),
        help="Output TCRi archive-member inventory TSV.",
    )
    parser.add_argument(
        "--nsclc-candidates-out",
        type=Path,
        default=Path("results/tables/tcri_nsclc_candidate_files.tsv"),
        help="Output likely GSE176022 NSCLC MANA/ViraFEST file candidates.",
    )
    args = parser.parse_args()

    archive_files = build_tcri_archive_inventory(args.archive)
    nsclc_candidates = build_tcri_nsclc_candidate_files(archive_files)

    args.archive_files_out.parent.mkdir(parents=True, exist_ok=True)
    args.nsclc_candidates_out.parent.mkdir(parents=True, exist_ok=True)
    archive_files.to_csv(args.archive_files_out, sep="\t", index=False)
    nsclc_candidates.to_csv(args.nsclc_candidates_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
