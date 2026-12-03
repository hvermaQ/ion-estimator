#!/usr/bin/env python3
"""Memory fits: A and p_th of  p_L = A·(p/p_th)^((d+1)/2)  on the estimator's round.

    set-up phase    uniform noise; must land near the borrowed values (A = 0.03, p_th = 0.01)
    experiment 1    one fit per hardware generation (decision 68c): the generation's noise with every
                    rate scaled by a common factor so that its two-qubit error equals each value of
                    --p; the fitted formula is then read at the generation's own p_2q
    experiment 2    the same with a wait between rounds (--wait-share: idle error of the wait as a
                    fraction of the two-qubit error), testing  p_eff = p_2q + idle/T2

Each point is the sum of the Z-basis and X-basis memory errors per round, over 3d rounds.

    .venv-sims/bin/python -m sims.experiments.memory --noise uniform
    .venv-sims/bin/python -m sims.experiments.memory --noise gen3 --decoders pymatching bposd
(run from ion-estimator/). Counts are kept in sims/results/ and resumed; the fit is written
to configs/fits/memory_<noise>.yaml.
"""

from __future__ import annotations

import argparse
import datetime
import math
import subprocess
import sys
from pathlib import Path

import yaml

from .. import noise as noise_mod
from ..fit import fit_power_law, rate
from ..memory import memory_circuit
from ..sample import BP, collect, collect_bp, task

ROOT = Path(__file__).resolve().parents[2]
FITS = ROOT / "configs/fits"
P_DEFAULT = (1e-3, 1.5e-3, 2e-3, 3e-3, 4e-3)
P_LOW = (5e-4, 7e-4)        # sampled at d <= P_LOW_MAX_D only: larger distances show too few errors there
P_LOW_MAX_D = 5
D_DEFAULT = (3, 5, 7, 9)     # decision 69b


def grid(ps, p_low, ds):
    """(p, d) pairs sampled: every p at every d, plus the low values at the small distances."""
    return [(p, d) for p in sorted(set(ps) | set(p_low)) for d in ds if p in ps or d <= P_LOW_MAX_D]


def make_noise(kind: str, p: float):
    """The noise whose two-qubit error is p: uniform, or a generation scaled to it."""
    if kind == "uniform":
        return noise_mod.uniform(p), None
    hw = noise_mod.hardware(int(kind.removeprefix("gen")))
    return noise_mod.from_hardware(hw, scale=p / hw.p_2q), hw


def tasks(kind: str, ps, ds, wait_share: float = 0.0, whole_faults: bool = False, p_low=()):
    for p, d in grid(ps, p_low, ds):
        nz, _ = make_noise(kind, p)
        # a wait whose idle error is wait_share · p_2q (at any scale: both scale together)
        t_wait = wait_share * nz.p_2q / nz.idle_rate if wait_share else 0.0
        if True:
            for basis in "ZX":
                yield task(memory_circuit(d, 3 * d, basis, nz, t_wait=t_wait), whole_faults=whole_faults,
                           experiment="memory", noise=kind,
                           p=p, d=d, basis=basis, rounds=3 * d, wait_share=wait_share)


def points(rows, decoder: str):
    """(p, d, p_L, sigma) per (p, d): Z-basis plus X-basis error per round. Points with no error seen in
    either basis are dropped."""
    by: dict = {}
    for r in rows:
        if r["decoder"] == decoder:
            by.setdefault((r["p"], r["d"]), {})[r["basis"]] = r
    out = []
    for (p, d), b in sorted(by.items()):
        if set(b) != {"Z", "X"} or min(b["Z"]["errors"], b["X"]["errors"]) == 0:
            continue
        (z, sz), (x, sx) = (rate(b[k]["errors"], b[k]["shots"], b[k]["rounds"]) for k in "ZX")
        out.append((p, d, z + x, math.hypot(sz, sx)))
    return out


def write_fit(out: dict, name: str, fits_dir: str | Path | None = None, stamp: bool = False) -> Path:
    """Write a fit file, keeping the decoders already in it that this run did not redo (the stages of
    sims/run_fits.sh add one decoder at a time). `stamp` (v1.9): write <name>_<date>_<time>.yaml instead,
    a new file that never replaces one already there."""
    folder = Path(fits_dir) if fits_dir else FITS
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"{name}.yaml"
    if stamp:
        path = folder / f"{name}_{datetime.datetime.now():%Y%m%d_%H%M%S}.yaml"
        while path.exists():
            path = path.with_name(path.stem + "x.yaml")
    elif path.exists():
        old = (yaml.safe_load(path.read_text()) or {}).get("decoders") or {}
        out = dict(out, decoders={**old, **out["decoders"]})
    path.write_text(yaml.safe_dump(out, sort_keys=False))
    try:
        print(f"wrote {path.relative_to(ROOT)}")
    except ValueError:
        print(f"wrote {path}")
    return path


def add_common(ap: argparse.ArgumentParser) -> None:
    ap.add_argument("--fits-dir", default=None, help="folder for the fit file (default configs/fits)")
    ap.add_argument("--results-prefix", default="", help="prefix of the counts files in sims/results (for trials)")


def _commit() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True,
                              text=True, check=True).stdout.strip()
    except Exception:
        return "unknown"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="uniform", help="uniform, or gen0 ... gen6")
    ap.add_argument("--p", type=float, nargs="+", default=list(P_DEFAULT), help="two-qubit error values sampled")
    ap.add_argument("--p-low", type=float, nargs="*", default=list(P_LOW),
                    help=f"lower two-qubit error values, sampled at d <= {P_LOW_MAX_D} only")
    ap.add_argument("--d", type=int, nargs="+", default=list(D_DEFAULT))
    ap.add_argument("--wait-share", type=float, default=0.0, help="idle error of the wait between rounds, as a fraction of p_2q")
    ap.add_argument("--decoders", nargs="+", default=["pymatching"], choices=("pymatching",) + BP)
    ap.add_argument("--max-shots", type=int, default=20_000_000)
    ap.add_argument("--max-errors", type=int, default=2000)
    ap.add_argument("--bp-max-d", "--bposd-max-d", dest="bp_max_d", type=int, default=5,
                    help="largest distance decoded with the belief-propagation decoders")
    ap.add_argument("--bp-max-shots", "--bposd-max-shots", dest="bp_max_shots", type=int, default=300_000)
    ap.add_argument("--bp-budget", type=float, default=300.0,
                    help="seconds of decoding per task for the belief-propagation decoders (caps their shots)")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    add_common(ap)
    a = ap.parse_args(argv)

    tag = f"memory_{a.noise}" + (f"_wait{a.wait_share:g}" if a.wait_share else "")
    rows = []
    if "pymatching" in a.decoders:
        rows += collect(tasks(a.noise, a.p, a.d, a.wait_share, p_low=a.p_low), ["pymatching"], a.max_shots, a.max_errors,
                        name=a.results_prefix + tag + "_pymatching", workers=a.workers, progress=not a.quiet)
    for dec in a.decoders:
        if dec in BP:
            ds = [d for d in a.d if d <= a.bp_max_d]
            rows += collect_bp(tasks(a.noise, a.p, ds, a.wait_share, whole_faults=True, p_low=a.p_low), dec, a.bp_budget,
                               a.bp_max_shots, a.max_errors, name=f"{a.results_prefix}{tag}_{dec}", workers=a.workers,
                               progress=not a.quiet)

    _, hw = make_noise(a.noise, a.p[0])
    out = {"experiment": "memory (docs/simulation_plan.md, experiments 1-2)", "noise": a.noise,
           "wait_share": a.wait_share, "rounds": "3d", "bases": "Z + X",
           "formula": "p_L = A * (p / p_th)^((d+1)/2), per patch per round; p = two-qubit error",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(),
                          "p_sampled": [float(p) for p in a.p], "p_low": [float(p) for p in a.p_low],
                          "distances": list(a.d),
                          "note": "values at the generation's own p_2q are extrapolated from the sampled p"},
           "decoders": {}}
    for dec in a.decoders:
        pts = points(rows, dec)
        try:
            f = fit_power_law(pts)
        except ValueError as e:
            print(f"{dec}: no fit ({e})")
            continue
        entry = {"A": {"value": f.A, "err": f.A_err}, "p_th": {"value": f.p_th, "err": f.p_th_err},
                 "chi2": f.chi2, "dof": f.dof,
                 "points": [{"p": float(p), "d": d, "p_L": float(y), "err": float(s),
                             "fit": float(f.p_logical(p, d))} for p, d, y, s in pts]}
        if hw is not None:
            entry["at_generation"] = {"p_2q": hw.p_2q, "p_L": {d: float(f.p_logical(hw.p_2q, d)) for d in a.d}}
        out["decoders"][dec] = entry
        print(f"{tag} [{dec}]  A = {f.A:.4g} ± {f.A_err:.2g}   p_th = {f.p_th:.4g} ± {f.p_th_err:.2g}   "
              f"chi2/dof = {f.chi2:.1f}/{f.dof}")
        for p, d, y, s in pts:
            print(f"    p = {p:.4g}  d = {d}   p_L = {y:.3e} ± {s:.1e}   fit {f.p_logical(p, d):.3e}")
    write_fit(out, tag, a.fits_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
