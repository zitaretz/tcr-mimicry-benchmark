"""Build normalized public pathogen TCR specificity references."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.viral import build_tcr_references


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/viral"),
        help="Directory containing cached TCR source files.",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/references/viral_tcr_sources.tsv"),
        help="TSV manifest of TCR sources to normalize.",
    )
    parser.add_argument(
        "--scope",
        choices=("viral", "pathogen"),
        default="viral",
        help="Antigen species scope to normalize from cached sources.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/processed/viral_tcrs.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    build_tcr_references(
        manifest_path=args.manifest,
        raw_dir=args.raw_dir,
        antigen_scope=args.scope,
    ).to_csv(
        args.out,
        sep="\t",
        index=False,
    )


if __name__ == "__main__":
    main()
