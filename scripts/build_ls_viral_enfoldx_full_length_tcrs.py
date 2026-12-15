"""Run thimble/stitchr for the enFoldX top-Boltz TCRs."""

from __future__ import annotations

import argparse
import shutil
import subprocess
from pathlib import Path

from tcrmimicry.enfoldx import (
    build_enfoldx_full_length_tcrs,
    build_thimble_command,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--stitchr-input",
        type=Path,
        default=Path("results/tables/ls_viral_enfoldx_top_boltz_stitchr.tsv"),
        help="thimble/stitchr input TSV from the top-Boltz enFoldX handoff.",
    )
    parser.add_argument(
        "--thimble-output",
        type=Path,
        default=Path("results/tables/ls_viral_enfoldx_top_boltz_thimble.tsv"),
        help="Raw thimble output TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_enfoldx_top_boltz_full_length_tcrs.tsv"),
        help="Canonical output TSV with TCR_name, TRA_aa, and TRB_aa.",
    )
    parser.add_argument(
        "--species",
        default="HUMAN",
        help="stitchr species value.",
    )
    parser.add_argument(
        "--receptor",
        default="ab",
        help="stitchr receptor value.",
    )
    parser.add_argument(
        "--thimble",
        default="thimble",
        help="thimble executable.",
    )
    parser.add_argument(
        "--skip-thimble",
        action="store_true",
        help="Normalize an existing --thimble-output without invoking thimble.",
    )
    parser.add_argument(
        "--tcr-name-column",
        default="TCR_name",
        help="TCR name column in the thimble output.",
    )
    parser.add_argument(
        "--tra-aa-column",
        default="TRA_aa",
        help="Full-length TRA amino-acid column in the thimble output.",
    )
    parser.add_argument(
        "--trb-aa-column",
        default="TRB_aa",
        help="Full-length TRB amino-acid column in the thimble output.",
    )
    args = parser.parse_args()

    if not args.skip_thimble:
        executable = shutil.which(args.thimble)
        if executable is None:
            raise SystemExit(
                f"Could not find {args.thimble!r}. Install stitchr and rerun, "
                "or pass --skip-thimble with an existing thimble TSV."
            )

        args.thimble_output.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            build_thimble_command(
                stitchr_input_path=args.stitchr_input,
                thimble_output_path=args.thimble_output,
                species=args.species,
                receptor=args.receptor,
                executable=executable,
            ),
            check=True,
        )

    full_length_tcrs = build_enfoldx_full_length_tcrs(
        read_table(args.thimble_output),
        tcr_name_column=args.tcr_name_column,
        tra_aa_column=args.tra_aa_column,
        trb_aa_column=args.trb_aa_column,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    full_length_tcrs.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
