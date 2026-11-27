"""Join LS-vs-viral candidates to validated LS clinical annotations."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import build_clinical_overlap_report
from tcrmimicry.io import read_table

OUTPUTS = {
    "candidate_clinical_overlap": "ls_viral_candidate_clinical_overlap.tsv",
    "clinical_clone_summary": "ls_viral_clinical_clone_summary.tsv",
    "clinical_group_summary": "ls_viral_clinical_group_summary.tsv",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--candidate-shortlist",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_shortlist.tsv"),
        help="Triaged LS-vs-viral candidate shortlist TSV.",
    )
    parser.add_argument(
        "--validated-tcrs",
        type=Path,
        default=Path("data/processed/ls_validated_tcrs.tsv"),
        help="Validated Lynch syndrome TCR TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/tables"),
        help="Output directory for clinical overlap TSVs.",
    )
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    report = build_clinical_overlap_report(
        read_table(args.candidate_shortlist),
        read_table(args.validated_tcrs),
    )

    for name, filename in OUTPUTS.items():
        report[name].to_csv(args.out_dir / filename, sep="\t", index=False)


if __name__ == "__main__":
    main()
