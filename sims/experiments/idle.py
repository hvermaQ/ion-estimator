#!/usr/bin/env python3
"""Idle fit (experiment 2): does waiting enter the logical error as the estimator assumes?

The estimator prices a round that follows a wait with  p_eff = p_2q + idle/T2  in the memory formula.
Here a patch waits between rounds for a time whose idle error is  w · p_2q  (w = the wait share), so
the estimator predicts  p_L(w) = p_L(0) · (1 + w)^((d+1)/2).  The simulation gives the weight c in

    p_eff = p_2q + c · idle/T2 ,        c = ((p_L(w) / p_L(0))^(2/(d+1)) − 1) / w

c = 1 is the estimator's assumption. Waiting is dephasing (Z errors), which flips logical X only, so
c below 1 is expected. Errors are Z-basis plus X-basis per round, as in the memory fit.

    .venv-sims/bin/python -m sims.experiments.idle --noise gen3
(run from ion-estimator/). Writes configs/fits/idle_<noise>.yaml.
"""

from __future__ import annotations

import argparse
import datetime
import math
import sys

import yaml

from ..sample import BP, collect, collect_bp
from . import memory
from .memory import _commit, add_common, write_fit


def weight(y0: float, s0: float, yw: float, sw: float, d: int, w: float) -> tuple[float, float]:
    """(c, its standard error) from the errors without and with a wait of share w."""
    k = (d + 1) / 2
    ratio = yw / y0
    c = (ratio ** (1 / k) - 1) / w
    rel = math.hypot(s0 / y0, sw / yw)
    return c, ratio ** (1 / k) * rel / (k * w)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="gen0", help="gen0 ... gen6 (uniform noise has no idle error)")
    ap.add_argument("--p", type=float, nargs="+", default=[2e-3, 3e-3])
    ap.add_argument("--d", type=int, nargs="+", default=[3, 5])
    ap.add_argument("--shares", type=float, nargs="+", default=[0.1, 0.3, 1.0], help="idle error of the wait / p_2q")
    ap.add_argument("--decoders", nargs="+", default=["pymatching"], choices=("pymatching",) + BP)
    ap.add_argument("--max-shots", type=int, default=20_000_000)
    ap.add_argument("--max-errors", type=int, default=5000)
    ap.add_argument("--bp-max-shots", "--bposd-max-shots", dest="bp_max_shots", type=int, default=200_000)
    ap.add_argument("--bp-budget", type=float, default=300.0)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    add_common(ap)
    a = ap.parse_args(argv)
    if a.noise == "uniform":
        raise SystemExit("uniform noise has no idle error; give a generation")

    out = {"experiment": "idle error between rounds (docs/simulation_plan.md, experiment 2)", "noise": a.noise,
           "formula": "p_eff = p_2q + c * idle / T2; the estimator assumes c = 1",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(),
                          "p_sampled": [float(p) for p in a.p], "distances": list(a.d), "wait_shares": list(a.shares)},
           "decoders": {}}
    for dec in a.decoders:
        cap = a.max_shots if dec == "pymatching" else a.bp_max_shots
        by = {}
        for w in [0.0] + list(a.shares):
            kw = dict(name=f"{a.results_prefix}idle_{a.noise}_w{w:g}_{dec}", workers=a.workers, progress=not a.quiet)
            if dec in BP:
                rows = collect_bp(memory.tasks(a.noise, a.p, a.d, w, whole_faults=True), dec, a.bp_budget, cap,
                                  a.max_errors, **kw)
            else:
                rows = collect(memory.tasks(a.noise, a.p, a.d, w), [dec], cap, a.max_errors, **kw)
            for p, d, y, s in memory.points(rows, dec):
                by[p, d, w] = (y, s)
        pts = []
        for (p, d, w), (yw, sw) in sorted(by.items()):
            if w and (p, d, 0.0) in by:
                c, err = weight(*by[p, d, 0.0], yw, sw, d, w)
                pts.append({"p": float(p), "d": d, "wait_share": w, "p_L": float(yw), "p_L_no_wait": float(by[p, d, 0.0][0]),
                            "c": float(c), "err": float(err)})
        if not pts:
            print(f"{dec}: no points")
            continue
        wts = [1 / q["err"] ** 2 for q in pts]
        c = sum(wt * q["c"] for wt, q in zip(wts, pts)) / sum(wts)
        spread = math.sqrt(sum(wt * (q["c"] - c) ** 2 for wt, q in zip(wts, pts)) / sum(wts))
        out["decoders"][dec] = {"c_idle": {"value": c, "err": max(spread, 1 / math.sqrt(sum(wts)))}, "points": pts}
        print(f"idle_{a.noise} [{dec}]  c = {c:.3f} (spread {spread:.3f}) over {len(pts)} points; the estimator assumes 1")
        for q in pts:
            print(f"    p = {q['p']:.4g}  d = {q['d']}  wait share {q['wait_share']:g}:  c = {q['c']:.3f} ± {q['err']:.3f}")
    write_fit(out, f"idle_{a.noise}", a.fits_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
