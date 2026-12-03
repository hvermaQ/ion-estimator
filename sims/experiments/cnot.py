#!/usr/bin/env python3
"""Transversal CNOT fits (experiment 3): the threshold penalty α_th, and whether one round per CNOT suffices.

The estimator lowers the threshold of a round that follows x transversal CNOTs:

    p_th,eff = p_th / (1 + α_th · x)                  (α_th = 1/6 borrowed from Zhou et al.)

Three runs on two patches, per decoder, at each sampled two-qubit error p and distance d:

    reference   rounds only, no CNOT                   -> A, p_th of two memories
    cnot        a CNOT before every round              -> p_th with x = 1 (A held at the reference's)
    cnot2       a CNOT before every second round       -> error per CNOT step with two rounds

    α_th = p_th(reference) / p_th(cnot) − 1

One round per CNOT suffices if a step of (CNOT, two rounds) is no better than a step of (CNOT, one
round); the ratio of the two is reported.

Errors are per patch per round: Z-basis plus X-basis runs, a shot failing if either patch's logical
value flips, halved for the two patches.

Decoders: "ordered" (two matching passes; the decoder of record, which keeps the distance) and belief
propagation ("bposd" is v1.9's joint comparison, at d <= --bp-max-d: how much ordered matching leaves
behind). Correlated matching is not offered: across a CNOT it loses distance (design decision 74d). Each
decoder samples the same tasks with its own shots.

    .venv-sims/bin/python -m sims.experiments.cnot --noise uniform
    .venv-sims/bin/python -m sims.experiments.cnot --noise gen3 --decoders ordered bposd
(run from ion-estimator/). Writes a new file configs/fits/cnot_<noise>_<date>_<time>.yaml
(decision 74c; the estimator reads the newest file holding its decoder), or configs/fits/cnot_<noise>.yaml
with --no-stamp, adding to the decoders already there.
"""

from __future__ import annotations

import argparse
import datetime
import math
import sys

import yaml

from ..cnot import cnot_circuit
from ..fit import fit_power_law, fit_threshold, rate
from ..sample import BP, collect, collect_bp, task
from .memory import D_DEFAULT, P_DEFAULT, P_LOW, P_LOW_MAX_D, _commit, add_common, grid, make_noise, write_fit

RUNS = {"reference": dict(with_cnot=False, rounds_per_cnot=1), "cnot": dict(with_cnot=True, rounds_per_cnot=1),
        "cnot2": dict(with_cnot=True, rounds_per_cnot=2)}


def tasks(kind: str, ps, ds, runs=tuple(RUNS), p_low=()):
    for p, d in grid(ps, p_low, ds):
        nz, _ = make_noise(kind, p)
        if True:
            for run in runs:
                kw = RUNS[run]
                for basis in "ZX":
                    yield task(cnot_circuit(d, 3 * d, basis, nz, **kw), whole_faults=True, experiment="cnot",
                               noise=kind, run=run, p=p, d=d, basis=basis, steps=3 * d,
                               rounds=3 * d * kw["rounds_per_cnot"] + 1)


def points(rows, decoder: str, run: str, per: str = "rounds"):
    """(p, d, error, sigma) per (p, d) for one run: Z-basis plus X-basis, per patch, per round or per step."""
    by: dict = {}
    for r in rows:
        if r["decoder"] == decoder and r["run"] == run:
            by.setdefault((r["p"], r["d"]), {})[r["basis"]] = r
    out = []
    for (p, d), b in sorted(by.items()):
        if set(b) != {"Z", "X"} or min(b["Z"]["errors"], b["X"]["errors"]) == 0:
            continue
        (z, sz), (x, sx) = (rate(b[k]["errors"], b[k]["shots"], b[k][per]) for k in "ZX")
        out.append((p, d, (z + x) / 2, math.hypot(sz, sx) / 2))
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="uniform", help="uniform, or gen0 ... gen6")
    ap.add_argument("--p", type=float, nargs="+", default=list(P_DEFAULT))
    ap.add_argument("--p-low", type=float, nargs="*", default=list(P_LOW),
                    help=f"lower two-qubit error values, sampled at d <= {P_LOW_MAX_D} only")
    ap.add_argument("--d", type=int, nargs="+", default=list(D_DEFAULT))
    ap.add_argument("--decoders", nargs="+", default=["ordered"], choices=("ordered",) + BP)
    ap.add_argument("--max-shots", type=int, default=10_000_000)
    ap.add_argument("--max-errors", type=int, default=2000)
    ap.add_argument("--bp-max-d", "--bposd-max-d", dest="bp_max_d", type=int, default=5)
    ap.add_argument("--bp-max-shots", "--bposd-max-shots", dest="bp_max_shots", type=int, default=200_000)
    ap.add_argument("--bp-budget", type=float, default=300.0,
                    help="seconds of decoding per task for the belief-propagation decoders (caps their shots)")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--no-stamp", action="store_true",
                    help="write configs/fits/cnot_<noise>.yaml (adding to it) instead of a new timestamped file")
    add_common(ap)
    a = ap.parse_args(argv)

    tag = f"cnot_{a.noise}"
    rows = []
    for dec in a.decoders:
        ds = a.d if dec == "ordered" else [d for d in a.d if d <= a.bp_max_d]
        if dec == "ordered":
            rows += collect(tasks(a.noise, a.p, ds, p_low=a.p_low), [dec], a.max_shots, a.max_errors, name=f"{a.results_prefix}{tag}_{dec}",
                            workers=a.workers, progress=not a.quiet)
        else:
            rows += collect_bp(tasks(a.noise, a.p, ds, p_low=a.p_low), dec, a.bp_budget, a.bp_max_shots, a.max_errors,
                               name=f"{a.results_prefix}{tag}_{dec}", workers=a.workers, progress=not a.quiet)

    out = {"experiment": "transversal CNOT, two patches (docs/simulation_plan.md, experiment 3)", "noise": a.noise,
           "steps": "3d", "bases": "Z + X",
           "formula": "p_th,eff = p_th / (1 + alpha_th * x); error per patch per round",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(),
                          "p_sampled": [float(p) for p in a.p], "distances": list(a.d)},
           "decoders": {}}
    for dec in a.decoders:
        ref, cn = points(rows, dec, "reference"), points(rows, dec, "cnot")
        try:
            f0 = fit_power_law(ref)
            p_th1, p_th1_err = fit_threshold(cn, f0.A)
        except ValueError as e:
            print(f"{dec}: no fit ({e})")
            continue
        alpha = f0.p_th / p_th1 - 1
        alpha_err = (f0.p_th / p_th1) * math.hypot(f0.p_th_err / f0.p_th, p_th1_err / p_th1)
        step1 = {(p, d): (y, s) for p, d, y, s in points(rows, dec, "cnot", "steps")}
        step2 = {(p, d): (y, s) for p, d, y, s in points(rows, dec, "cnot2", "steps")}
        ratios = [{"p": float(p), "d": d, "one_round": float(step1[p, d][0]), "two_rounds": float(step2[p, d][0]),
                   "ratio": float(step2[p, d][0] / step1[p, d][0])} for (p, d) in sorted(step1) if (p, d) in step2]
        entry = {"reference": {"A": {"value": f0.A, "err": f0.A_err}, "p_th": {"value": f0.p_th, "err": f0.p_th_err}},
                 "p_th_with_cnot": {"value": p_th1, "err": p_th1_err},
                 "alpha_th": {"value": alpha, "err": alpha_err},
                 "error_per_cnot_step": ratios,
                 "points": {"reference": [{"p": float(p), "d": d, "p_L": float(y), "err": float(s)} for p, d, y, s in ref],
                            "cnot": [{"p": float(p), "d": d, "p_L": float(y), "err": float(s)} for p, d, y, s in cn]}}
        out["decoders"][dec] = entry
        print(f"{tag} [{dec}]  reference: A = {f0.A:.4g}, p_th = {f0.p_th:.4g} ± {f0.p_th_err:.2g};  "
              f"with a CNOT per round: p_th = {p_th1:.4g} ± {p_th1_err:.2g};  alpha_th = {alpha:.3f} ± {alpha_err:.2g}")
        if ratios:
            mean = sum(r["ratio"] for r in ratios) / len(ratios)
            print(f"    error of a step (CNOT + 2 rounds) / (CNOT + 1 round): mean {mean:.2f} over {len(ratios)} points")
    write_fit(out, tag, a.fits_dir, stamp=not a.no_stamp)
    return 0


if __name__ == "__main__":
    sys.exit(main())
