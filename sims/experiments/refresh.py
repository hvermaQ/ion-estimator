#!/usr/bin/env python3
"""Does a gate after skipped rounds need a fresh round first? (decision 71d, "to check later"; v1.6)

The tuned scheduler lets an idle patch skip rounds for up to τ*. With `round_interval_refresh: true` a
gate on such a patch waits one sweep while the patch gets a round; with `false` the gate goes at once
and the round after it catches the wait's errors. Two patches, transversal CNOTs (experiment 3's
circuit), each step preceded by a wait τ:

    direct     wait τ → CNOT → round
    refresh    wait τ → round → CNOT → round
    reference  τ = 0, direct (experiment 3's cnot run)

Error per CNOT step, per patch (Z plus X basis, halved for the two patches). The scheduler's charges
to compare with: direct ≈ ratio(τ)·p_L,1 (one round after the CNOT at the lowered threshold), refresh ≈
ratio(τ)·p_L,0 + p_L,1 plus one sweep of delay. If direct is no worse than refresh, the refresh only
costs time.

τ per distance: --tau (seconds, the same for every d), or τ* from configs/fits/interval_<noise>.yaml.
Rates are scaled to --p as in experiment 11 (idle error scaled with the gates, τ kept in seconds).

    .venv-sims/bin/python -m sims.experiments.refresh --noise gen3 --d 3 5 7
(from ion-estimator/). Writes configs/fits/refresh_<noise>_<time>.yaml, never over an earlier file.
"""

from __future__ import annotations

import argparse
import datetime
import math
import sys
from pathlib import Path

import yaml

from ..cnot import cnot_circuit
from ..fit import rate
from ..sample import collect, task
from .memory import FITS, ROOT, _commit, make_noise

P_SIM = 2e-3
VARIANTS = {"direct": dict(refresh=False), "refresh": dict(refresh=True)}


def taus_from_table(noise: str, ds) -> dict:
    path = FITS / f"interval_{noise}.yaml"
    if not path.exists():
        raise SystemExit(f"no {path}: give --tau, or write the interval table first (sims/write_interval_table.py)")
    dist = (yaml.safe_load(path.read_text()) or {}).get("distances") or {}
    out = {}
    for d in ds:
        ts = (dist.get(d) or {}).get("tau_star")
        if ts:
            out[d] = float(ts)
    return out


def tasks(noise: str, p: float, taus: dict):
    nz, _ = make_noise(noise, p)
    for d, tau in sorted(taus.items()):
        for name, kw in [("reference", dict(refresh=False))] + list(VARIANTS.items()):
            t = 0.0 if name == "reference" else tau
            rounds = 1 + 3 * d * (2 if kw["refresh"] else 1)
            for basis in "ZX":
                yield task(cnot_circuit(d, 3 * d, basis, nz, t_before=t, **kw), whole_faults=True,
                           experiment="refresh", noise=noise, run=name, p=p, d=d, tau=t, basis=basis,
                           steps=3 * d, rounds=rounds)


def per_step(rows, decoder: str) -> dict:
    """{(d, run): (error per step per patch, sigma)}."""
    by: dict = {}
    for r in rows:
        if r["decoder"] == decoder:
            by.setdefault((r["d"], r["run"]), {})[r["basis"]] = r
    out = {}
    for key, b in by.items():
        if set(b) != {"Z", "X"} or min(b["Z"]["errors"], b["X"]["errors"]) == 0:
            continue
        (z, sz), (x, sx) = (rate(b[k]["errors"], b[k]["shots"], b[k]["steps"]) for k in "ZX")
        out[key] = ((z + x) / 2, math.hypot(sz, sx) / 2)
    return out


def output_path(noise: str, fits_dir: str | None) -> Path:
    folder = Path(fits_dir) if fits_dir else FITS
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"refresh_{noise}_{datetime.datetime.now():%Y%m%d_%H%M%S}.yaml"
    if path.exists():
        raise FileExistsError(path)
    return path


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="gen3", help="gen0 ... gen6")
    ap.add_argument("--p", type=float, default=P_SIM)
    ap.add_argument("--d", type=int, nargs="+", default=[3, 5, 7])
    ap.add_argument("--tau", type=float, default=None, help="wait before each CNOT step in seconds (default: τ* per d)")
    ap.add_argument("--max-shots", type=int, default=10_000_000)
    ap.add_argument("--max-errors", type=int, default=1000)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--fits-dir", default=None)
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    taus = {d: a.tau for d in a.d} if a.tau is not None else taus_from_table(a.noise, a.d)
    if not taus:
        raise SystemExit("no distance with a wait to test")
    rows = collect(tasks(a.noise, a.p, taus), ["ordered"], a.max_shots, a.max_errors,
                   name=f"refresh_{a.noise}_p{a.p:g}_ordered", workers=a.workers, progress=not a.quiet)
    res = per_step(rows, "ordered")
    out = {"experiment": "refresh before a gate after skipped rounds (decision 71d)", "noise": a.noise, "p_sim": a.p,
           "decoder": "ordered", "steps": "3d", "bases": "Z + X, per patch",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(),
                          "taus": {int(d): float(t) for d, t in taus.items()}},
           "distances": {}}
    for d, tau in sorted(taus.items()):
        e = {"tau": tau}
        for run in ("reference", "direct", "refresh"):
            if (d, run) in res:
                e[run] = {"per_step": res[d, run][0], "err": res[d, run][1]}
        if "direct" in e and "refresh" in e:
            e["direct_over_refresh"] = e["direct"]["per_step"] / e["refresh"]["per_step"]
        out["distances"][int(d)] = e
        print(f"d = {d}, tau {tau * 1e3:.3g} ms: " + ", ".join(
            f"{run} {e[run]['per_step']:.3e}" for run in ("reference", "direct", "refresh") if run in e)
              + (f"; direct / refresh {e['direct_over_refresh']:.2f}" if "direct_over_refresh" in e else ""))
    path = output_path(a.noise, a.fits_dir)
    path.write_text(yaml.safe_dump(out, sort_keys=False))
    print(f"wrote {path.relative_to(ROOT) if path.is_relative_to(ROOT) else path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
