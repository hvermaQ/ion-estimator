#!/usr/bin/env python3
"""Recompute the end-to-end reference outputs (tests/golden/, v1.8 L4) and show what changed.

    .venv/bin/python scripts/update_golden.py              # compare only: print the differences per case
    .venv/bin/python scripts/update_golden.py --write      # also write the new outputs (after reading the diff)
    .venv/bin/python scripts/update_golden.py --case toffoli__gen3__roadmap

A changed reference is a changed result: write only when the difference is understood and intended, and say
why in the commit message."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
import golden_cases as G  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true", help="write the new outputs")
    ap.add_argument("--case", action="append", default=None, help="only these cases (by name)")
    a = ap.parse_args(argv)
    G.GOLDEN.mkdir(exist_ok=True)
    changed = 0
    for circ, kw, gen in G.cases():
        name = G.case_name(circ, kw, gen)
        if a.case and name not in a.case:
            continue
        t = time.time()
        new = G.compute(circ, kw, gen)
        old = G.load(name)
        diff = ["new case"] if old is None else G.differences(old, new)
        status = "unchanged" if not diff else f"{len(diff)} difference(s)"
        print(f"{name}: {status} ({time.time() - t:.0f} s)", flush=True)
        for line in diff[:40]:
            print(f"    {line}")
        if diff:
            changed += 1
            if a.write:
                G.path(name).write_text(json.dumps(new, indent=1, sort_keys=True) + "\n")
                print(f"    written {G.path(name).relative_to(G.ROOT)}")
    print(f"{changed} case(s) changed" + ("" if a.write or not changed else "; rerun with --write to store them"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
