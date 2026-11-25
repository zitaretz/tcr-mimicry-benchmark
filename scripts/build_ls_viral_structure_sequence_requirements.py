"""Build missing sequence requirements for planned LS-vs-viral structures."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.modeling import build_structure_sequence_requirements


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model-plan",
        type=Path,
        default=Path("results/tables/ls_viral_structure_model_plan.tsv"),
        help="Planned LS-vs-viral TCR-pMHC model TSV.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/ls_viral_structure_sequence_requirements.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    requirements = build_structure_sequence_requirements(read_table(args.model_plan))
    requirements.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
