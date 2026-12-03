#!/usr/bin/env python3
"""Show what a circuit becomes before scheduling: logical operation counts, synthesised rotations,
and (with --ops) the operation list with dependencies. Needs no hardware config.

    .venv/bin/python scripts/show_lowering.py --circuit builtin:toffoli --ops

The same tool is installed as the command ion-lowering.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ion_estimator.cli import lowering_main  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    return lowering_main(argv)


if __name__ == "__main__":
    raise SystemExit(main())
