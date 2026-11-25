"""Build summary tables for the labeled LS-vs-viral benchmark."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.summary import build_benchmark_summary

OUTPUTS = {
    "clone_summary": "ls_viral_benchmark_clone_summary.tsv",
    "hla_summary": "ls_viral_benchmark_hla_summary.tsv",
    "viral_species_summary": "ls_viral_benchmark_viral_species_summary.tsv",
    "peptide_quantiles": "ls_viral_benchmark_peptide_quantiles.tsv",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--benchmark",
        type=Path,
        default=Path("data/processed/ls_viral_benchmark.tsv"),
        help="Labeled LS-vs-viral benchmark table.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/tables"),
        help="Directory for benchmark summary TSVs.",
    )
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    summaries = build_benchmark_summary(read_table(args.benchmark))

    for name, filename in OUTPUTS.items():
        summaries[name].to_csv(args.out_dir / filename, sep="\t", index=False)


if __name__ == "__main__":
    main()
