#!/usr/bin/env python3
"""Experiment 11 (decision 70): how often should a waiting patch get a round?

A patch waits a time tau before each round, on top of the fixed part of its visit (cooling, basis
changes, readout, reset). Waiting adds Z errors from the idle law (decision 70b)

    p_Z(t) = gamma t (+) sin^2(pi f t),        a (+) b = a + b - 2ab

gamma in 1/s, f in Hz; extracting adds the round's own errors. The figure of merit is the error per
unit time (decision 70d)

    R(tau) = (p_Z + p_X(tau)) / (t_visit + tau)

p_Z, p_X: the Z- and X-basis memory errors per round. Waiting adds only Z errors, which the Z basis does
not see, so p_Z is one number per d. tau* minimises R; the gain is R(0) / R(tau*).

Grid: gamma (multiples of the generation's 1/T2) x f (Hz). Each curve's tau runs on a log grid around
where the wait's idle error reaches p_2q, plus tau = 0 (back to back). Rates are scaled to where errors
can be sampled (decision 68c): gamma by s, f by sqrt(s), which keeps tau* in seconds (exactly for the
linear term, for the quadratic while its angle is small). The quadratic term is used up to its first
maximum only (f (t_wait + t_fixed) < 1/2 at the simulated f).

tau* of a curve is read from its simulated points (a parabola in log(period) near the lowest point,
and the lowest sampled point itself, both reported), with no model of how errors grow.

Fitted law per d (decision 70e), a hypothesis to test, not the result: the form of Haug, Bharti and
Aolita's ansatz with q from the circuit, fitted to every curve at once:

    p_X(tau) = B (1 + q(tau) / (eps p_2q))^alpha

q(tau): idle error of a data qubit over one period (the wait chunk and the four layers), from the law.
It is fitted where p_X is at most FIT_MAX_RATIO times its back-to-back value: further out the patch
nears threshold, the power form stops holding, and those points lie far past any optimum.
A second fit on the axis curves alone (gamma = 0 or f = 0) predicts the mixed curves: the held-out test.

    .venv-sims/bin/python -m sims.experiments.interval --plan
    .venv-sims/bin/python -m sims.experiments.interval --noise gen3
    .venv-sims/bin/python -m sims.experiments.interval --noise gen0 --quick      (transfer check)
(run from ion-estimator/). Counts are kept in sims/results/ and resumed; the fit goes to a new
file configs/fits/interval_<noise>_<time>.yaml, never over an earlier one.
"""

from __future__ import annotations

import argparse
import datetime
import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import yaml

from .. import noise as noise_mod
from ..fit import rate
from ..memory import memory_circuit
from ..sample import collect, task
from .memory import FITS, ROOT, _commit

P_SIM = 2e-3                                   # scaled two-qubit error of the simulation
D_DEFAULT = (3, 5, 7)
GAMMA_REL = (0.0, 1 / 3, 1.0, 3.0, 10.0)       # gamma in units of the generation's 1/T2
FREQ = (0.0, 0.03, 0.1, 0.3, 1.0)              # f in Hz (H2-1E emulator: 0.086 Hz, "cycles" reading)
QUICK_GAMMA_REL, QUICK_FREQ = (0.0, 1.0, 10.0), (0.0, 0.1, 1.0)
N_TAU, TAU_SPAN = 11, 30.0                     # nonzero waits per curve, and their span either side
MAX_FAIL = 0.3                                 # failure probability per shot above which a point is dropped
FIT_MAX_RATIO = 10.0                           # the law is fitted where p_X <= this x its back-to-back value
SAT_RATIO = 30.0                               # a curve ends before its first point above this x back to back
GAIN_MIN, GAIN_SIGMA = 1.05, 3.0               # feasibility: gain at least 1.05, at 3 sigma


# ---- the noise and the period -------------------------------------------------------------------

def scaled_noise(gen: int, p: float, gamma: float, f: float):
    """(noise, scale) of generation `gen` with every rate scaled so that p_2q = p; the idle law set to
    gamma (1/s) and f (Hz), both given unscaled."""
    hw = noise_mod.hardware(gen)
    s = p / hw.p_2q
    nz = noise_mod.from_hardware(hw, scale=s)
    nz = replace(nz, idle_rate=s * gamma, quad_freq=math.sqrt(s) * f,
                 label=f"{nz.label} gamma={gamma:g}/s f={f:g}Hz")
    return nz, s


def t_visit(nz) -> float:
    """Time of one visit of a patch that stays in its zone: the fixed part and four layers."""
    return nz.t_visit_fixed + 4 * nz.t_layer


def chunk(t, gamma: float, f: float):
    """Z-error probability of one chunk of time t under the idle law (decision 70b)."""
    t = np.asarray(t, dtype=float)
    lin = np.minimum(gamma * t, 0.5)
    quad = np.sin(np.pi * f * t) ** 2
    return lin + quad - 2 * lin * quad


def q_period(tau, gamma: float, f: float, t_fixed: float, t_layer: float):
    """Idle error of a data qubit over one period, as the circuit applies it: the wait chunk
    (tau + the visit's fixed part) and the four layers, each twirled on its own."""
    keep = (1 - 2 * chunk(np.asarray(tau, float) + t_fixed, gamma, f)) * (1 - 2 * chunk(t_layer, gamma, f)) ** 4
    return (1 - keep) / 2


def valid(tau, f_sim: float, t_fixed: float):
    """The quadratic term up to its first maximum (pi f t < pi/2) at the simulated f."""
    return f_sim * (np.asarray(tau, float) + t_fixed) < 0.5


def tau_estimate(gamma: float, f: float, p_2q: float) -> float:
    """The wait whose idle error reaches p_2q: p_2q / gamma (linear), sqrt(p_2q) / (pi f) (quadratic,
    small angle), the shorter of the two; 1 s with no idle error."""
    c = []
    if gamma > 0:
        c.append(p_2q / gamma)
    if f > 0:
        c.append(math.sqrt(p_2q) / (math.pi * f))
    return min(c) if c else 1.0


def tau_grid(gamma: float, f: float, p_2q: float, f_sim: float, t_fixed: float,
             n: int = N_TAU, span: float = TAU_SPAN) -> list[float]:
    """tau = 0 and n waits on a log grid around `tau_estimate`, kept where the quadratic term is valid."""
    est = tau_estimate(gamma, f, p_2q)
    taus = np.geomspace(est / span, est * span, n)
    return [0.0] + [float(f"{t:.6g}") for t in taus[valid(taus, f_sim, t_fixed)]]


# ---- the tasks --------------------------------------------------------------------------------

def curves(gen: int, gamma_rel, freqs) -> list[tuple[float, float]]:
    """(gamma, f) of every curve, gamma in 1/s. No curve without idle error: there waiting always pays
    (p_X does not change, R falls as 1/(t_visit + tau)), which needs no simulation."""
    T2 = noise_mod.hardware(gen).T2
    return [(float(f"{g / T2:.6g}"), float(f)) for g in gamma_rel for f in freqs if g or f]


def plan(gen: int, p: float, ds, gamma_rel, freqs, n_tau: int = N_TAU, span: float = TAU_SPAN):
    """Every point to sample: (d, basis, gamma, f, tau). The Z basis once per d (it does not see the wait)."""
    hw = noise_mod.hardware(gen)
    out = []
    for d in ds:
        out.append((d, "Z", 0.0, 0.0, 0.0))
        for gamma, f in curves(gen, gamma_rel, freqs):
            nz, _ = scaled_noise(gen, p, gamma, f)
            for tau in tau_grid(gamma, f, hw.p_2q, nz.quad_freq, nz.t_visit_fixed, n_tau, span):
                out.append((d, "X", gamma, f, tau))
    return out


def _circuit_text(args) -> str:
    gen, p, (d, basis, gamma, f, tau) = args
    nz, _ = scaled_noise(gen, p, gamma, f)
    return str(memory_circuit(d, 3 * d, basis, nz, t_wait=tau))


def _metadata(gen: int, p: float, pt) -> dict:
    d, basis, gamma, f, tau = pt
    return dict(experiment="interval", noise=f"gen{gen}", p=p, d=d, basis=basis, gamma=gamma, f=f, tau=tau,
                rounds=3 * d)


def tasks(gen: int, p: float, points, workers: int | None = None):
    """The sinter tasks. Circuits are built in parallel (appending gates from Python is the slow part,
    seconds per circuit at d = 7) and passed back as text, which Stim parses quickly."""
    import os
    from concurrent.futures import ProcessPoolExecutor

    import stim
    points = list(points)
    n = workers or max(1, (os.cpu_count() or 2) - 1)
    with ProcessPoolExecutor(n) as ex:
        texts = list(ex.map(_circuit_text, [(gen, p, pt) for pt in points], chunksize=4))
    return [task(stim.Circuit(t), **_metadata(gen, p, pt)) for t, pt in zip(texts, points)]


def saved_rows(name: str, gen: int, p: float, points) -> list[dict]:
    """The counts already in sims/results/<name>.csv for these points, without building any circuit."""
    import json

    import sinter
    from ..sample import RESULTS
    path = RESULTS / f"{name}.csv"
    if not path.exists():
        raise FileNotFoundError(path)
    wanted = {json.dumps(_metadata(gen, p, pt), sort_keys=True) for pt in points}
    rows: dict = {}
    for st in sinter.read_stats_from_csv_files(path):
        key = json.dumps(st.json_metadata, sort_keys=True)
        if key in wanted and st.decoder == "pymatching":
            r = rows.setdefault(key, dict(st.json_metadata, decoder=st.decoder, shots=0, errors=0, discards=0,
                                          seconds=0.0))
            r["shots"] += st.shots
            r["errors"] += st.errors
            r["discards"] += st.discards
            r["seconds"] += st.seconds
    return list(rows.values())


# ---- the analysis -----------------------------------------------------------------------------

def per_round(rows, d: int, basis: str, gamma: float, f: float):
    """[(tau, p, sigma)] for one curve, errors per round; points failing more than MAX_FAIL of their
    shots, or with no error, are dropped."""
    out = []
    for r in rows:
        if (r["d"], r["basis"], r["gamma"], r["f"]) == (d, basis, gamma, f) and r["errors"] > 0:
            if r["errors"] / r["shots"] < MAX_FAIL:
                out.append((r["tau"], *rate(r["errors"], r["shots"], r["rounds"])))
    return sorted(out)


def optimum(period, R, sR, rel: float = 1.3, n_boot: int = 2000, seed: int = 0) -> dict:
    """The period of lowest R: a weighted parabola in log(period) through log R over the points within
    `rel` of the lowest (at least 5), never the lowest sampled point; its interval from a parametric
    bootstrap (16th-84th percentile). After qec_timing.analysis.interval.optimum."""
    x, y, s = np.log(period), np.asarray(R, float), np.asarray(sR, float)
    i = int(np.argmin(y))
    w = np.where(y <= rel * y[i])[0]
    lo, hi = int(w.min()), int(w.max())
    while hi - lo + 1 < 5 and (lo > 0 or hi < len(y) - 1):
        lo, hi = max(lo - 1, 0), min(hi + 1, len(y) - 1)
    sl = slice(lo, hi + 1)

    def vertex(yy):
        if hi - lo + 1 < 3:
            return x[sl][np.argmin(yy[sl])], np.log(yy[sl].min())
        a, b, c = np.polyfit(x[sl], np.log(yy[sl]), 2, w=yy[sl] / s[sl])
        if a <= 0:
            k = np.argmin(yy[sl])
            return x[sl][k], np.log(yy[sl][k])
        v = float(np.clip(-b / (2 * a), x[sl][0], x[sl][-1]))
        return v, a * v * v + b * v + c

    rng = np.random.default_rng(seed)
    boots = [vertex(np.maximum(y + rng.normal(0, s), 1e-300))[0] for _ in range(n_boot)]
    v, logr = vertex(y)
    q16, q84 = np.exp(np.percentile(boots, [16, 84]))
    return {"period": float(np.exp(v)), "lo": float(q16), "hi": float(q84), "R": float(np.exp(logr)),
            "lowest": int(i), "interior": bool(0 < i < len(y) - 1)}


def curve_result(rows, d: int, gamma: float, f: float, pz: tuple[float, float], tv: float) -> dict | None:
    """R(tau) of one curve, its optimum, the gain over back to back and whether waiting is feasible."""
    pts = per_round(rows, d, "X", gamma, f)
    if not pts or pts[0][0] != 0.0:
        return None
    # near saturation p_X cannot grow and R falls as 1/tau again: a false minimum. Stop before it.
    over = [i for i, (_, y, _) in enumerate(pts) if y > SAT_RATIO * pts[0][1]]
    pts = pts[:over[0]] if over else pts
    if len(pts) < 3:
        return None
    taus = np.array([t for t, _, _ in pts])
    px = np.array([y for _, y, _ in pts])
    sx = np.array([e for _, _, e in pts])
    period = tv + taus
    R = (pz[0] + px) / period
    sR = np.hypot(pz[1], sx) / period
    opt = optimum(period, R, sR)
    tau_star = max(opt["period"] - tv, 0.0)
    gain = R[0] / opt["R"]
    j = opt["lowest"]
    sig = (R[0] - R[j]) / math.hypot(sR[0], sR[j]) if j else 0.0
    return {"gamma": gamma, "f": f,
            "points": [{"tau": float(t), "p_X": float(y), "err": float(e), "R": float(r), "R_err": float(sr)}
                       for t, y, e, r, sr in zip(taus, px, sx, R, sR)],
            "tau_star": float(tau_star), "tau_star_lowest": float(taus[j]),
            "tau_lo": float(max(opt["lo"] - tv, 0.0)),
            "tau_hi": float(max(opt["hi"] - tv, 0.0)), "interior": opt["interior"],
            "gain": float(gain), "gain_sigma": float(sig),
            "feasible": bool(opt["interior"] and gain >= GAIN_MIN and sig >= GAIN_SIGMA)}


# ---- the fitted law ---------------------------------------------------------------------------

def law_px(tau, gamma_s: float, f_s: float, nz, B: float, eps: float, alpha: float):
    """p_X(tau) of the law at the simulated (scaled) rates."""
    q = q_period(tau, gamma_s, f_s, nz.t_visit_fixed, nz.t_layer)
    return B * (1 + q / (eps * nz.p_2q)) ** alpha


def fit_law(curve_list, d: int, nz0, s: float) -> dict:
    """Least squares in log p_X over the given curves (decision 70e): B, eps, alpha."""
    from scipy.optimize import least_squares
    data = []
    for c in curve_list:
        y0 = c["points"][0]["p_X"]
        pts = [q for q in c["points"] if q["p_X"] <= FIT_MAX_RATIO * y0]
        if len(pts) < 3:
            continue
        tau = np.array([q["tau"] for q in pts])
        y = np.array([q["p_X"] for q in pts])
        e = np.array([q["err"] for q in pts])
        data.append((s * c["gamma"], math.sqrt(s) * c["f"], tau, y, e))
    if not data:
        raise ValueError("no curves to fit")

    def resid(th):
        B, eps, alpha = math.exp(th[0]), math.exp(th[1]), th[2]
        return np.concatenate([(np.log(law_px(tau, g, f, nz0, B, eps, alpha)) - np.log(y)) / (e / y)
                               for g, f, tau, y, e in data])

    y0 = min(float(dt[3][0]) for dt in data)
    res = least_squares(resid, [math.log(y0), 0.0, 0.7 * (d + 1) / 2])
    dof = max(res.fun.size - 3, 1)
    chi2 = float(res.fun @ res.fun / dof)
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac) * max(chi2, 1.0)
        se = [float(math.sqrt(max(cov[i, i], 0.0))) for i in range(3)]
    except np.linalg.LinAlgError:
        se = [math.nan] * 3
    B, eps, alpha = math.exp(res.x[0]), math.exp(res.x[1]), float(res.x[2])
    return {"B": B, "eps": eps, "eps_rel_err": se[1], "alpha": alpha, "alpha_err": se[2],
            "implied_g": 2 * alpha / (d + 1), "chi2_dof": chi2, "points": int(res.fun.size)}


_TAU_FINE = np.r_[0.0, np.geomspace(1e-6, 1e3, 4000)]


def law_rate(tau, gamma: float, f: float, nz0, s: float, law: dict, pz: float):
    """R(tau) of the law; gamma, f unscaled, pz the Z-basis error per round (scaled)."""
    px = law_px(tau, s * gamma, math.sqrt(s) * f, nz0, law["B"], law["eps"], law["alpha"])
    return (pz + px) / (t_visit(nz0) + np.asarray(tau, float))


def law_optimum(gamma: float, f: float, nz0, s: float, law: dict, pz: float) -> tuple[float, float, bool]:
    """(tau*, gain, interior) of the law: its first local minimum, searched where the quadratic term is
    valid (a saturated idle error would otherwise give a spurious minimum at the end of the grid).
    interior False: R falls over the whole search (tau* is then its end, a lower bound)."""
    taus = _TAU_FINE[valid(_TAU_FINE, math.sqrt(s) * f, nz0.t_visit_fixed)]
    R = law_rate(taus, gamma, f, nz0, s, law, pz)
    rising = np.nonzero(np.diff(R) > 0)[0]
    k = int(rising[0]) if rising.size else len(R) - 1
    return float(taus[k]), float(R[0] / R[k]), bool(rising.size)


# ---- main -------------------------------------------------------------------------------------

def output_path(noise: str, fits_dir: str | Path | None = None) -> Path:
    """A new fit file; an existing one is never written over."""
    folder = Path(fits_dir) if fits_dir else FITS
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"interval_{noise}_{datetime.datetime.now():%Y%m%d_%H%M%S}.yaml"
    if path.exists():
        raise FileExistsError(path)
    return path


def analyse(rows, gen: int, p: float, ds, gamma_rel, freqs) -> dict:
    nz0, s = scaled_noise(gen, p, 0.0, 0.0)
    tv = t_visit(nz0)
    out = {}
    for d in ds:
        z = per_round(rows, d, "Z", 0.0, 0.0)
        if not z:
            print(f"d = {d}: no Z-basis point")
            continue
        pz = (z[0][1], z[0][2])
        cs = [c for c in (curve_result(rows, d, g, f, pz, tv) for g, f in curves(gen, gamma_rel, freqs)) if c]
        entry = {"p_Z": {"value": float(pz[0]), "err": float(pz[1])}, "curves": cs}
        idle = [c for c in cs if c["gamma"] or c["f"]]
        if len(idle) >= 2:
            law = fit_law(idle, d, nz0, s)
            for c in cs:
                c["tau_star_law"], c["gain_law"], c["interior_law"] = law_optimum(c["gamma"], c["f"], nz0, s,
                                                                                  law, pz[0])
            entry["law"] = law
            axes = [c for c in idle if not (c["gamma"] and c["f"])]
            mixed = [c for c in idle if c["gamma"] and c["f"] and c["interior"]]
            if len(axes) >= 2 and mixed:
                law_ax = fit_law(axes, d, nz0, s)
                held = []
                for c in mixed:
                    t, _, _ = law_optimum(c["gamma"], c["f"], nz0, s, law_ax, pz[0])
                    held.append({"gamma": c["gamma"], "f": c["f"], "tau_star_sim": c["tau_star"],
                                 "tau_star_law": t, "rel": t / c["tau_star"] - 1 if c["tau_star"] else math.nan})
                entry["law_axes_only"] = law_ax
                entry["held_out"] = held
        out[d] = entry
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="gen3", help="gen0 ... gen6 (reference: gen3)")
    ap.add_argument("--p", type=float, default=P_SIM, help="scaled two-qubit error of the simulation")
    ap.add_argument("--d", type=int, nargs="+", default=list(D_DEFAULT))
    ap.add_argument("--gamma-rel", type=float, nargs="+", default=None, help="gamma in units of 1/T2")
    ap.add_argument("--freq", type=float, nargs="+", default=None, help="f in Hz")
    ap.add_argument("--quick", action="store_true", help="the reduced grid of the transfer checks")
    ap.add_argument("--n-tau", type=int, default=N_TAU)
    ap.add_argument("--span", type=float, default=TAU_SPAN)
    ap.add_argument("--max-shots", type=int, default=10_000_000)
    ap.add_argument("--max-errors", type=int, default=1000)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--plan", action="store_true", help="print the points and stop")
    ap.add_argument("--analyse-only", action="store_true",
                    help="no sampling: analyse the counts already saved for these points")
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--fits-dir", default=None)
    ap.add_argument("--results-prefix", default="")
    a = ap.parse_args(argv)
    if not a.noise.startswith("gen"):
        raise SystemExit("give a generation: gen0 ... gen6")
    gen = int(a.noise.removeprefix("gen"))
    gamma_rel = a.gamma_rel or (QUICK_GAMMA_REL if a.quick else GAMMA_REL)
    freqs = a.freq or (QUICK_FREQ if a.quick else FREQ)

    pts = plan(gen, a.p, a.d, gamma_rel, freqs, a.n_tau, a.span)
    if a.plan:
        nz0, s = scaled_noise(gen, a.p, 0.0, 0.0)
        print(f"{a.noise}: scale {s:.4g} (p_2q {a.p:g}), t_visit {t_visit(nz0) * 1e3:.3f} ms, "
              f"{len(curves(gen, gamma_rel, freqs))} curves x {len(a.d)} distances, {len(pts)} points")
        for d in a.d:
            for g, f in curves(gen, gamma_rel, freqs):
                taus = [t for dd, b, gg, ff, t in pts if (dd, b, gg, ff) == (d, "X", g, f)]
                print(f"  d={d} gamma={g:.3g}/s f={f:g}Hz: {len(taus)} waits, "
                      f"{taus[1] * 1e3 if len(taus) > 1 else 0:.3g} to {taus[-1] * 1e3:.3g} ms")
        return 0

    name = f"{a.results_prefix}interval_{a.noise}_p{a.p:g}_pymatching"
    if a.analyse_only:
        rows = saved_rows(name, gen, a.p, pts)
        print(f"{len(rows)} of {len(pts)} points have saved counts")
    else:
        rows = collect(tasks(gen, a.p, pts, a.workers), ["pymatching"], a.max_shots, a.max_errors, name=name,
                       workers=a.workers, progress=not a.quiet)
    res = analyse(rows, gen, a.p, a.d, gamma_rel, freqs)
    nz0, s = scaled_noise(gen, a.p, 0.0, 0.0)
    hw = noise_mod.hardware(gen)
    out = {"experiment": "syndrome-extraction interval (decision 70, experiment 11)", "noise": a.noise,
           "p_sim": a.p, "scale": s, "p_2q": hw.p_2q, "T2": hw.T2, "t_visit": t_visit(nz0),
           "t_fixed": nz0.t_visit_fixed, "t_layer": nz0.t_layer, "rounds": "3d", "decoder": "pymatching",
           "idle_law": "Z with gamma t (+) sin^2(pi f t) per chunk; gamma 1/s, f Hz (unscaled below)",
           "figure_of_merit": "R(tau) = (p_Z + p_X(tau)) / (t_visit + tau), per round errors at the scaled rates",
           "law": "p_X(tau) = B (1 + q(tau) / (eps p_2q))^alpha at the scaled rates; q from the idle law. "
                  "A hypothesis (the paper's form), tested by its held-out curves; tau* per curve is model-free",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(),
                          "gamma_rel": [float(g) for g in gamma_rel], "freq": [float(f) for f in freqs],
                          "n_tau": a.n_tau, "span": a.span, "counts": f"sims/results/{name}.csv"},
           "distances": res}
    path = output_path(a.noise, a.fits_dir)
    path.write_text(yaml.safe_dump(out, sort_keys=False))
    print(f"wrote {path.relative_to(ROOT) if path.is_relative_to(ROOT) else path}")
    for d, e in res.items():
        law = e.get("law", {})
        print(f"d = {d}: alpha {law.get('alpha', math.nan):.3f} (g {law.get('implied_g', math.nan):.2f}), "
              f"eps {law.get('eps', math.nan):.3g}, chi2/dof {law.get('chi2_dof', math.nan):.1f}")
        for c in e["curves"]:
            print(f"    gamma={c['gamma']:.3g}/s f={c['f']:g}Hz: tau* {c['tau_star'] * 1e3:.3g} ms "
                  f"[{c['tau_lo'] * 1e3:.3g}, {c['tau_hi'] * 1e3:.3g}], gain {c['gain']:.2f} "
                  f"({c['gain_sigma']:.1f} sigma){'  feasible' if c['feasible'] else ''}")
        for h in e.get("held_out", []):
            print(f"    held out gamma={h['gamma']:.3g} f={h['f']:g}: law {h['tau_star_law'] * 1e3:.3g} ms "
                  f"against {h['tau_star_sim'] * 1e3:.3g} ms ({h['rel']:+.0%})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
