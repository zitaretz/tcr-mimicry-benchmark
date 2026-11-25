"""Smoke-check rebuilt local TSV and PNG outputs."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.outputs import check_rebuilt_outputs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Project root containing rebuilt outputs.",
    )
    args = parser.parse_args()

    try:
        summary = check_rebuilt_outputs(args.root)
    except ValueError as error:
        raise SystemExit(str(error)) from None

    print(summary.to_csv(sep="\t", index=False), end="")


if __name__ == "__main__":
    main()
