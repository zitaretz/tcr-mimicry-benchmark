"""Normalize public SOTON dMMR CRC VDJServer AIRR TRB rows."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.soton import normalize_soton_airr_rearrangements


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/references/soton_dmmr_crc_samples.tsv"),
        help="SOTON TRB VDJServer sample manifest.",
    )
    parser.add_argument(
        "--raw",
        type=Path,
        default=Path("data/raw/vdjserver/soton_dmmr_crc/soton_trb_rearrangements.tsv.gz"),
        help="Raw AIRR rearrangement rows downloaded from VDJServer.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/soton_dmmr_crc_tcr_beta.tsv"),
        help="Output normalized productive SOTON TCR-beta TSV.",
    )
    args = parser.parse_args()

    normalized = normalize_soton_airr_rearrangements(
        rearrangements=read_table(args.raw),
        sample_manifest=read_table(args.manifest),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    normalized.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
