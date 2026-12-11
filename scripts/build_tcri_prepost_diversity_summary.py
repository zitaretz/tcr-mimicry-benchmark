"""Summarize paired ICB pre/post TCR diversity by response."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.tcri import (
    build_tcri_all_cell_prepost_deltas,
    summarize_tcri_all_cell_prepost_response,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--summary",
        type=Path,
        default=Path("results/tables/tcri_all_cell_public_viral_summary.tsv"),
        help="All-cell public-viral TCRi pre/post summary TSV.",
    )
    parser.add_argument(
        "--deltas-out",
        type=Path,
        default=Path("results/tables/tcri_all_cell_prepost_deltas.tsv"),
        help="Output TSV path for paired post-minus-pre patient deltas.",
    )
    parser.add_argument(
        "--response-out",
        type=Path,
        default=Path("results/tables/tcri_all_cell_prepost_response_summary.tsv"),
        help="Output TSV path for response-level paired delta medians.",
    )
    args = parser.parse_args()

    deltas = build_tcri_all_cell_prepost_deltas(read_table(args.summary))
    response = summarize_tcri_all_cell_prepost_response(deltas)

    args.deltas_out.parent.mkdir(parents=True, exist_ok=True)
    deltas.to_csv(args.deltas_out, sep="\t", index=False)

    args.response_out.parent.mkdir(parents=True, exist_ok=True)
    response.to_csv(args.response_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
