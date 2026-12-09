"""Extract the TCRi Figure 4 NSCLC MANA/ViraFEST clonotype table."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.tcri import (
    TCRI_FIGURE4_MEMBER,
    extract_tcri_figure4_clonotypes_from_archive,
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
        "--member",
        default=TCRI_FIGURE4_MEMBER,
        help="Figure 4 notebook member inside the Zenodo tarball.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/tcri_nsclc_figure4_clonotypes.tsv"),
        help="Output normalized NSCLC MANA/ViraFEST clonotype TSV.",
    )
    args = parser.parse_args()

    clonotypes = extract_tcri_figure4_clonotypes_from_archive(
        args.archive,
        member=args.member,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    clonotypes.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
