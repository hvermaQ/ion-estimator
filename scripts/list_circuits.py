#!/usr/bin/env python3
"""List the built-in circuits and the other circuit inputs the estimator accepts.
The same tool is installed as the command ion-circuits."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ion_estimator.cli import circuits_main  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    return circuits_main(argv)


if __name__ == "__main__":
    raise SystemExit(main())
