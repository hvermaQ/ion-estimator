#!/usr/bin/env python3
"""T gadget (experiment 5): the decode window k.

After the CNOT between the data patch and the helper, the helper is read out; its value decides
whether the data patch gets an S correction. The decoder settles that value from k rounds of the data
patch after the CNOT (k = 3 in the estimator, after Turner et al.). Here the helper holds |0> as a stand-in for
the T state, so the right value is known, and the probability that the decoded value is wrong is
measured for each k.

k_needed: the smallest k whose error is within `--tolerance` (default 15%) of the error at the largest
k simulated, at every sampled (p, d); beyond it, waiting longer buys nothing.

    .venv-sims/bin/python -m sims.experiments.tgadget --noise gen3
(run from ion-estimator/). Writes configs/fits/tgadget_<noise>.yaml.
"""

from __future__ import annotations

import argparse
import datetime
import math
import sys

from ..gadgets import t_gadget_circuit
from ..sample import collect, task
from .memory import _commit, add_common, make_noise, write_fit


def tasks(kind: str, ps, ds, ks):
    for p in ps:
        nz, _ = make_noise(kind, p)
        for d in ds:
            for k in ks:
                yield task(t_gadget_circuit(d, k, nz), whole_faults=True, experiment="tgadget", noise=kind, p=p, d=d, k=k)


def k_needed(points: list[dict], tolerance: float) -> int | None:
    """Smallest k that is within tolerance (and two standard errors) of the largest k at every (p, d)."""
    by: dict = {}
    for q in points:
        by.setdefault((q["p"], q["d"]), {})[q["k"]] = q
    need = []
    for curve in by.values():
        top = curve[max(curve)]
        if top["error"] <= 0:
            continue
        ok = [k for k, q in sorted(curve.items())
              if q["error"] <= top["error"] * (1 + tolerance) + 2 * math.hypot(q["err"], top["err"])]
        # the first k from which every larger k also qualifies
        good = max(curve)
        for k in sorted(curve, reverse=True):
            if k in ok:
                good = k
            else:
                break
        need.append(good)
    return max(need) if need else None


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="uniform")
    ap.add_argument("--p", type=float, nargs="+", default=[1e-3, 2e-3, 3e-3])
    ap.add_argument("--d", type=int, nargs="+", default=[3, 5, 7])
    ap.add_argument("--k", type=int, nargs="+", default=[0, 1, 2, 3, 4, 5, 8])
    ap.add_argument("--tolerance", type=float, default=0.15)
    ap.add_argument("--decoders", nargs="+", default=["ordered"], choices=["ordered"])
    ap.add_argument("--max-shots", type=int, default=20_000_000)
    ap.add_argument("--max-errors", type=int, default=2000)
    ap.add_argument("--bp-budget", type=float, default=300.0, help="unused (matching only); accepted for run_fits.sh")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    add_common(ap)
    a = ap.parse_args(argv)

    tag = f"tgadget_{a.noise}"
    rows = collect(tasks(a.noise, a.p, a.d, a.k), ["ordered"], a.max_shots, a.max_errors,
                   name=f"{a.results_prefix}{tag}_ordered", workers=a.workers, progress=not a.quiet)
    pts = []
    for r in sorted(rows, key=lambda r: (r["p"], r["d"], r["k"])):
        e = r["errors"] / r["shots"]
        pts.append({"p": float(r["p"]), "d": r["d"], "k": r["k"], "error": e,
                    "err": math.sqrt(max(e * (1 - e), 1 / r["shots"] ** 2) / r["shots"]), "shots": r["shots"]})
    need = k_needed(pts, a.tolerance)
    if need is not None:
        need = max(1, need)          # the gadget always has its buffer round
    out = {"experiment": "T gadget, decode window (docs/simulation_plan.md, experiment 5)", "noise": a.noise,
           "stand_in": "helper and data patch in |0>; error = decoded helper value wrong",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(), "tolerance": a.tolerance,
                          "p_sampled": [float(p) for p in a.p], "distances": list(a.d), "k": list(a.k)},
           "decoders": {"ordered": {"k_needed": need, "points": pts}}}
    print(f"{tag} [ordered]  k needed = {need} (estimator: 3)")
    for p in a.p:
        for d in a.d:
            cur = [q for q in pts if q["p"] == p and q["d"] == d]
            if cur:
                print(f"    p = {p:.4g}  d = {d}:  " + "  ".join(f"k={q['k']}: {q['error']:.2e}" for q in cur))
    write_fit(out, tag, a.fits_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
