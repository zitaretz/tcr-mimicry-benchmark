"""Build the final enFoldX CSV for top Boltz candidates with stitched TCRs."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from tcrmimicry.enfoldx import (
    build_enfoldx_complex_csv,
    build_enfoldx_full_length_status,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("results/tables/ls_viral_enfoldx_top_boltz_manifest.tsv"),
        help="Top-candidate enFoldX handoff manifest TSV.",
    )
    parser.add_argument(
        "--full-length-tcrs",
        type=Path,
        default=Path("results/tables/ls_viral_enfoldx_top_boltz_full_length_tcrs.tsv"),
        help="Full-length stitchr output with one row per TCR_name.",
    )
    parser.add_argument(
        "--out-status",
        type=Path,
        default=Path("results/tables/ls_viral_enfoldx_top_boltz_full_length_status.tsv"),
        help="Output status TSV after joining stitched full-length TCRs.",
    )
    parser.add_argument(
        "--out-csv",
        type=Path,
        default=Path("results/model_inputs/enfoldx/ls_viral_top_boltz.csv"),
        help="Output enFoldX-ready complex CSV.",
    )
    parser.add_argument(
        "--tcr-name-column",
        default="TCR_name",
        help="TCR name column in the full-length TCR table.",
    )
    parser.add_argument(
        "--tra-aa-column",
        default="TRA_aa",
        help="Full-length TRA amino-acid column in the full-length TCR table.",
    )
    parser.add_argument(
        "--trb-aa-column",
        default="TRB_aa",
        help="Full-length TRB amino-acid column in the full-length TCR table.",
    )
    args = parser.parse_args()

    full_length_tcrs = (
        read_table(args.full_length_tcrs)
        if args.full_length_tcrs.exists()
        else pd.DataFrame()
    )
    status = build_enfoldx_full_length_status(
        read_table(args.manifest),
        full_length_tcrs,
        tcr_name_column=args.tcr_name_column,
        tra_aa_column=args.tra_aa_column,
        trb_aa_column=args.trb_aa_column,
    )
    enfoldx_csv = build_enfoldx_complex_csv(status)

    args.out_status.parent.mkdir(parents=True, exist_ok=True)
    status.to_csv(args.out_status, sep="\t", index=False)

    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    enfoldx_csv.to_csv(args.out_csv, index=False)


if __name__ == "__main__":
    main()
