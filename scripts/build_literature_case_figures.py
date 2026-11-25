"""Build PNG figures for hand-curated literature cross-reactivity cases."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.figures import (
    build_literature_case_figures,
    save_literature_case_figures,
)
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--pair-scores",
        type=Path,
        default=Path("data/processed/known_crossreactive_pair_scores.tsv"),
        help="Scored hand-curated literature cross-reactivity TSV.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/figures"),
        help="Directory for PNG figures.",
    )
    args = parser.parse_args()

    figures = build_literature_case_figures(
        known_crossreactive_pairs=read_table(args.pair_scores),
    )
    save_literature_case_figures(figures, args.out_dir)


if __name__ == "__main__":
    main()
