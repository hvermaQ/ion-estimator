#!/usr/bin/env python3
"""Helper for runs/run_analyses.sh -L: list a hardware file's layout variants, or a model's route model.

    list_layouts.py configs/hardware/qccd_2029_apollo_roadmap.yaml
        one line per variant: <G> <crystal_ions> <variant name>   (the v1.1 reference G = 1, whole patch first)
    list_layouts.py --route-model configs/model/tiled.yaml
        flat | routed
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ion_estimator.config import hardware_variants, load_model  # noqa: E402


def main(argv: list[str]) -> int:
    if len(argv) == 2 and argv[0] == "--route-model":
        print(load_model(argv[1]).route_model)
        return 0
    if len(argv) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    for v in hardware_variants(argv[0]):
        print(v.G, v.crystal_ions if v.crystal_ions is not None else "patch", v.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
