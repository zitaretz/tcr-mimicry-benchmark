"""Score hand-curated literature cross-reactivity cases."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.literature import score_known_crossreactive_pairs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--pairs",
        type=Path,
        default=Path("data/references/known_crossreactive_pairs.tsv"),
        help="Hand-curated literature cross-reactivity table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/known_crossreactive_pair_scores.tsv"),
        help="Scored output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    scores = score_known_crossreactive_pairs(read_table(args.pairs))
    scores.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
