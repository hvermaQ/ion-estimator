#!/usr/bin/env python3
"""The interval table the tuned scheduler reads (design decision 71a, i, j): configs/fits/interval_<gen>.yaml.

Per distance, at the generation's own idle rate (gamma = 1/T2, no quadratic term), from experiment 11:

    tau_star   the curve's model-free optimum (decision 70e), or null where waiting is not feasible
               (no interior optimum, or a gain below 1.05 at 3 sigma): the scheduler then rounds every sweep
    waits      every simulated wait whose run fails less than half its shots (the per-round conversion
               needs P < 1/2). The 30x cut of decision 70e serves only to find tau_star, so it is not
               applied here (71i)
    ratio      (p_Z + p_X(wait)) / (p_Z + p_X(0)), per-round errors at the simulation's scaled rates,
               as measured (the scheduler interpolates linearly and never charges below 1, 71j)

Sources are experiment-11 fit files (configs/fits/interval_<gen>_<time>.yaml), each naming its counts file.
A distance is taken from the first source listed that has it; a later source with the same distance is
reported under ``overlap`` (its tau_star, gain and the largest ratio difference at common waits), which is
how the 2e-3 and 4e-3 runs check that the ratio carries across rates (71h).

    python -m sims.write_interval_table --noise gen3 configs/fits/interval_gen3_20261120_131637.yaml [more ...]

(from ion-estimator/). Writes configs/fits/interval_<noise>.yaml, never over an existing file
(move the old one away first, or give --out). Needs only the fit and counts files, no simulation.
"""

from __future__ import annotations

import argparse
import csv
import datetime
import json
import math
import sys
from pathlib import Path

import yaml

from .fit import rate

ROOT = Path(__file__).resolve().parents[1]          # ion-estimator/
FITS = ROOT / "configs" / "fits"
REL_TOL = 1e-4                                      # gamma written with 6 digits in the fit files


def own_curve(entry: dict, T2: float) -> dict:
    """The curve at gamma = 1/T2, f = 0 of one distance of a fit file."""
    g0 = 1.0 / T2
    for c in entry.get("curves") or ():
        if c["f"] == 0 and abs(c["gamma"] - g0) <= REL_TOL * g0:
            return c
    raise ValueError(f"no curve at gamma = 1/T2 = {g0:.6g}/s, f = 0")


def counts(path: Path, noise: str, p_sim: float, d: int, gamma: float) -> list[tuple[float, int, int, int]]:
    """[(tau, shots, errors, rounds)] of the X-basis points of one curve, shots of repeated rows summed."""
    acc: dict[float, list[int]] = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, skipinitialspace=True):
            if r.get("decoder", "").strip() != "pymatching":
                continue
            m = json.loads(r["json_metadata"])
            if (m.get("experiment") != "interval" or m.get("noise") != noise or m.get("basis") != "X"
                    or m.get("d") != d or m.get("f") != 0 or not math.isclose(m.get("p", -1), p_sim, rel_tol=1e-9)
                    or not math.isclose(m.get("gamma", -1), gamma, rel_tol=REL_TOL)):
                continue
            a = acc.setdefault(float(m["tau"]), [0, 0, int(m["rounds"])])
            a[0] += int(r["shots"])
            a[1] += int(r["errors"])
    return sorted((tau, s, e, n) for tau, (s, e, n) in acc.items())


def curve_table(fit: dict, d: int, noise: str) -> dict:
    """The table entry of one distance from one fit file."""
    entry = fit["distances"][d]
    T2 = float(fit["T2"])
    c = own_curve(entry, T2)
    path = ROOT / fit["provenance"]["counts"]
    pts = [(tau, s, e, n) for tau, s, e, n in counts(path, noise, float(fit["p_sim"]), d, c["gamma"])
           if e > 0 and e / s < 0.5]
    if len(pts) < 2 or pts[0][0] != 0.0:
        raise ValueError(f"d = {d}: needs the back-to-back point and at least one wait in {path}")
    pz = float(entry["p_Z"]["value"])
    px = [rate(e, s, n) for _, s, e, n in pts]
    base = pz + px[0][0]
    return {"tau_star": float(c["tau_star"]) if c.get("feasible") else None,
            "gain": float(c["gain"]), "gain_sigma": float(c["gain_sigma"]), "feasible": bool(c.get("feasible")),
            "interior": bool(c.get("interior")), "tau_lo": float(c["tau_lo"]), "tau_hi": float(c["tau_hi"]),
            "p_sim": float(fit["p_sim"]), "p_Z": pz,
            "waits": [float(t) for t, _, _, _ in pts],
            "ratio": [(pz + x) / base for x, _ in px],
            "p_X": [float(x) for x, _ in px], "p_X_err": [float(sx) for _, sx in px],
            "shots": [int(s) for _, s, _, _ in pts], "errors": [int(e) for _, _, e, _ in pts]}


def build(noise: str, sources: list[Path]) -> dict:
    fits = [(p, yaml.safe_load(p.read_text())) for p in sources]
    for p, f in fits:
        if f.get("noise") != noise:
            raise ValueError(f"{p} is for {f.get('noise')}, not {noise}")
    out: dict = {}
    for p, f in fits:
        for d in sorted(f["distances"]):
            e = curve_table(f, int(d), noise)
            e["source"] = p.name
            if d not in out:
                out[d] = e
                continue
            first = out[d]
            common = {round(t, 9): r for t, r in zip(first["waits"], first["ratio"])}
            diffs = [abs(r / common[round(t, 9)] - 1) for t, r in zip(e["waits"], e["ratio"]) if round(t, 9) in common]
            first.setdefault("overlap", []).append(
                {"source": p.name, "p_sim": e["p_sim"], "tau_star": e["tau_star"], "gain": e["gain"],
                 "max_ratio_rel_diff": max(diffs) if diffs else None, "common_waits": len(diffs)})
    T2 = float(fits[0][1]["T2"])
    return {"experiment": "interval table for the tuned scheduler (decisions 71a, i, j)", "noise": noise,
            "T2": T2, "idle": "gamma = 1/T2, f = 0 (the generation's own idle rate)",
            "ratio": "(p_Z + p_X(wait)) / (p_Z + p_X(0)), per-round errors at the scaled rates; waits in s",
            "provenance": {"date": datetime.date.today().isoformat(), "sources": [p.name for p, _ in fits]},
            "distances": {int(d): out[d] for d in sorted(out)}}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", required=True, help="gen0 ... gen6")
    ap.add_argument("sources", nargs="+", help="experiment-11 fit files, first listed wins per distance")
    ap.add_argument("--out", default=None, help="output path (default configs/fits/interval_<noise>.yaml)")
    a = ap.parse_args(argv)
    out = Path(a.out) if a.out else FITS / f"interval_{a.noise}.yaml"
    if out.exists():
        print(f"{out} exists: never written over (move it away first, or give --out)", file=sys.stderr)
        return 1
    table = build(a.noise, [Path(s) for s in a.sources])
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(yaml.safe_dump(table, sort_keys=False))
    print(f"wrote {out}")
    for d, e in table["distances"].items():
        ts = f"{e['tau_star'] * 1e3:.3g} ms" if e["tau_star"] else "none (every sweep)"
        print(f"  d = {d}: tau* {ts}, gain {e['gain']:.2f}, waits to {e['waits'][-1] * 1e3:.3g} ms "
              f"(ratio {e['ratio'][-1]:.3g}), from {e['source']}"
              + "".join(f"; overlap {o['source']}: max ratio diff {o['max_ratio_rel_diff']:.0%}"
                        for o in e.get("overlap", []) if o["max_ratio_rel_diff"] is not None))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
