"""Rebuild local derived tables and figures in dependency order."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from tcrmimicry.pipeline import LOCAL_REBUILD_STEPS, run_steps, select_steps


def main() -> None:
    step_keys = [step.key for step in LOCAL_REBUILD_STEPS]

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--start-at",
        choices=step_keys,
        help="Start at this step instead of the first step.",
    )
    parser.add_argument(
        "--stop-after",
        choices=step_keys,
        help="Stop after this step instead of the last step.",
    )
    parser.add_argument(
        "--list-steps",
        action="store_true",
        help="Print rebuild steps and exit.",
    )
    args = parser.parse_args()

    try:
        steps = select_steps(
            start_at=args.start_at,
            stop_after=args.stop_after,
        )
    except ValueError as error:
        parser.error(str(error))

    if args.list_steps:
        for step in steps:
            print(f"{step.key}\t{step.script}\t{step.description}")
        return

    run_steps(
        steps,
        cwd=Path(__file__).resolve().parents[1],
        python=sys.executable,
    )


if __name__ == "__main__":
    main()
