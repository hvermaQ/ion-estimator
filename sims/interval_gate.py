#!/usr/bin/env python3
"""Gate of run-plan stage 1.3 (2026-11-24): does experiment 11 carry across simulation rates?

Compares, per overlapping distance (d = 7, 9), the newest p_sim = 4e-3 fit of a generation with its
p_sim = 2e-3 fit (via write_interval_table.build, which records the overlap). Passes when the gain differs
by at most GAIN_TOL and tau* by at most TAU_TOL (relative). The tolerances are twice the spread of the
2026-11-20 scale check at 1e-3 (gains within ~5%, tau* within ~15%, decision 70e). The ratio difference at
common waits is printed, not tested: near saturation the ratios separate by construction.

    .venv-sims/bin/python -m sims.interval_gate gen3        (exit 0 = pass, 1 = fail, 2 = no data)
"""
from __future__ import annotations

import sys
from pathlib import Path

import yaml

from .write_interval_table import FITS, build

GAIN_TOL, TAU_TOL = 0.10, 0.30


def newest(noise: str, p_sim: float, need: set[int]) -> Path | None:
    for path in sorted(FITS.glob(f"interval_{noise}_2026*.yaml"), reverse=True):
        f = yaml.safe_load(path.read_text())
        if abs(float(f.get("p_sim", 0)) - p_sim) < 1e-12 and need <= set(int(d) for d in f["distances"]):
            return path
    return None


def main(argv=None) -> int:
    noise = (argv or sys.argv[1:] or ["gen3"])[0]
    lo, hi = newest(noise, 2e-3, {7, 9}), newest(noise, 4e-3, {7, 9})
    if not lo or not hi:
        print(f"{noise}: missing fit (2e-3: {lo}, 4e-3: {hi})")
        return 2
    table = build(noise, [lo, hi])
    ok = True
    for d in (7, 9):
        e = table["distances"][d]
        o = e["overlap"][0]
        dg = abs(o["gain"] / e["gain"] - 1)
        dt = None if not (o["tau_star"] and e["tau_star"]) else abs(o["tau_star"] / e["tau_star"] - 1)
        good = dg <= GAIN_TOL and (dt is not None and dt <= TAU_TOL)
        ok &= good
        print(f"{noise} d = {d}: gain {e['gain']:.3g} (2e-3) vs {o['gain']:.3g} (4e-3), diff {dg:.1%}; "
              f"tau* {e['tau_star']} vs {o['tau_star']} s, diff {'n/a' if dt is None else f'{dt:.1%}'}; "
              f"max ratio diff {o['max_ratio_rel_diff']} over {o['common_waits']} waits -> {'ok' if good else 'FAIL'}")
    print(f"gate {'PASSED' if ok else 'FAILED'} ({lo.name} vs {hi.name})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
