"""Join Duzagac paired TCR barcodes to public Seurat cell states."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.duzagac import (
    build_duzagac_gex_sample_bridge,
    build_duzagac_tcr_state_join,
    summarize_duzagac_tcr_states,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--paired-tcrs",
        type=Path,
        default=Path("data/processed/duzagac_single_cell_paired_tcrs.tsv"),
        help="Duzagac paired alpha-beta TCR table.",
    )
    parser.add_argument(
        "--gex-cell-metadata",
        type=Path,
        default=Path("data/processed/duzagac_gex_cell_metadata.tsv"),
        help="Cell metadata exported from the Duzagac GSE313248 Seurat object.",
    )
    parser.add_argument(
        "--matches",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_beta_group_matches.tsv"),
        help="Duzagac recurrent-beta/viral-neighbor cell matches.",
    )
    parser.add_argument(
        "--state-joined-out",
        type=Path,
        default=Path("data/processed/duzagac_single_cell_tcr_states.tsv"),
        help="Output paired TCR table with joined Seurat states.",
    )
    parser.add_argument(
        "--sample-bridge-out",
        type=Path,
        default=Path("results/tables/duzagac_gex_sample_bridge.tsv"),
        help="Output barcode-overlap map from GEO VDJ samples to Seurat samples.",
    )
    parser.add_argument(
        "--state-summary-out",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_state_summary.tsv"),
        help="Output per-sample counts by joined Seurat state.",
    )
    args = parser.parse_args()

    paired_tcrs = read_table(args.paired_tcrs, dtype=str, low_memory=False)
    gex_cell_metadata = read_table(args.gex_cell_metadata, dtype=str, low_memory=False)
    matches = read_table(args.matches, dtype=str, low_memory=False)

    bridge = build_duzagac_gex_sample_bridge(paired_tcrs, gex_cell_metadata)
    tcr_states = build_duzagac_tcr_state_join(paired_tcrs, gex_cell_metadata)
    state_summary = summarize_duzagac_tcr_states(tcr_states, matches)

    args.sample_bridge_out.parent.mkdir(parents=True, exist_ok=True)
    bridge.to_csv(args.sample_bridge_out, sep="\t", index=False)

    args.state_joined_out.parent.mkdir(parents=True, exist_ok=True)
    tcr_states.to_csv(args.state_joined_out, sep="\t", index=False)

    args.state_summary_out.parent.mkdir(parents=True, exist_ok=True)
    state_summary.to_csv(args.state_summary_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
