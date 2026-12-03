#!/usr/bin/env python3
"""Run the estimator: scan (d, F_T, F_Y) for one circuit on one hardware roadmap point.

Examples (from the ion-estimator folder):

    .venv/bin/python scripts/run_estimate.py --circuit builtin:toffoli
    .venv/bin/python scripts/run_estimate.py --circuit builtin:qft --arg n=4 \
        --model configs/model/distillation.yaml
    .venv/bin/python scripts/run_estimate.py --circuit my_circuit.qasm --trace

Writes a JSON file with every point (and, with --trace, the full schedule of each frontier point)
to outputs/ in this repository, and prints a summary of the Pareto frontier. The same tool is
installed as the command ion-estimate, which writes to outputs/ in the current folder.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ion_estimator.cli import estimate_main  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    return estimate_main(argv, outputs=ROOT / "outputs")


if __name__ == "__main__":
    raise SystemExit(main())
