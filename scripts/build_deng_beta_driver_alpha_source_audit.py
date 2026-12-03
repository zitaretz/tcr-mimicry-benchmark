"""Audit source records for Deng missing viral alpha chains."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.deng import build_deng_beta_driver_alpha_source_audit
from tcrmimicry.io import read_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--alpha-rescue-queue",
        type=Path,
        default=Path("results/tables/deng_beta_driver_alpha_rescue_queue.tsv"),
        help="Missing viral alpha targets for Deng exact-beta structure drivers.",
    )
    parser.add_argument(
        "--viral-tcrs",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Normalized viral TCR reference table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/tables/deng_beta_driver_alpha_source_audit.tsv"),
        help="Output TSV path for viral source alpha-chain recoverability.",
    )
    args = parser.parse_args()

    audit = build_deng_beta_driver_alpha_source_audit(
        alpha_rescue_queue=read_table(args.alpha_rescue_queue),
        viral_tcrs=read_table(args.viral_tcrs),
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    audit.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
