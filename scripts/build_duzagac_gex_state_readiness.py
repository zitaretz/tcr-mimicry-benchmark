"""Check whether Duzagac paired scTCR cells are ready for scRNA state scoring."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.duzagac import build_duzagac_gex_state_readiness
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sample-summary",
        type=Path,
        default=Path("results/tables/duzagac_single_cell_sample_summary.tsv"),
        help="Duzagac per-sample paired-TCR yield table.",
    )
    parser.add_argument(
        "--geo-samples",
        type=Path,
        default=Path("results/tables/ls_geo_samples.tsv"),
        help="Parsed GEO sample inventory from scripts/fetch_geo_metadata.py.",
    )
    parser.add_argument(
        "--geo-supplementary-files",
        type=Path,
        default=Path("results/tables/ls_geo_supplementary_files.tsv"),
        help="Parsed GEO supplementary-file inventory.",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/geo/supplementary"),
        help="Directory containing the downloaded GSE313248 Seurat RDS.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/duzagac_gex_state_readiness.tsv"),
        help="Output TSV path for GSE313248 state-scoring readiness.",
    )
    args = parser.parse_args()

    readiness = build_duzagac_gex_state_readiness(
        sample_summary=read_table(args.sample_summary, dtype=str, low_memory=False),
        geo_samples=read_table(args.geo_samples, dtype=str, low_memory=False),
        supplementary_files=read_table(
            args.geo_supplementary_files,
            dtype=str,
            low_memory=False,
        ),
        raw_dir=args.raw_dir,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    readiness.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
