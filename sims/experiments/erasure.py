#!/usr/bin/env python3
"""Heralded erasures on memory (v1.7, design decision 72): the factor F the estimator multiplies every round by.

    F(x, d) = p_L(p_2q, p_e) / p_L(p_2q, 0),   x = p_e / p_2q

The circuit is experiment 1's memory (3d rounds, Z plus X basis per point, per round) with Stim's
HERALDED_ERASE(p_e) on both qubits after every two-qubit gate and once per round on each data qubit; each
herald is a detector (`surface.Builder.erase`). The generation's noise is scaled so that its two-qubit
error is --p (decision 68c), and p_e = x · p, so x is kept by the scaling.

Decoders (decision 72.2, settled 2026-11-24):
    heralded        the decoder of record: correlated matching on the herald-split model (sims/decoders.py)
    bposd           the cross-check at d <= --bp-max-d: belief propagation with the herald detectors
    pymatching      a reference that ignores the heralds: erasures as unknown errors (the estimator's
                    assumed figure F = (1 + x)^((d+1)/2) is its formula)
F is taken within one decoder (numerator and denominator), so at x = 0 each decoder is its own baseline.

Two modes:
    --check   stage 3.1 of the run plan: inject erasures only (no other fault) and decode with the full
              error model; every pattern of at most d − 1 erased locations must be corrected. Exhaustive
              up to --check-exhaustive locations, sampled (--check-samples) above. No sampling of noise.
    default   stage 3.2: F per d over --x, written to configs/fits/erasure_<noise>_<date>_<time>.yaml in
              the form the estimator reads; configs/fits/erasure_<noise>.yaml is written only if absent.

    .venv-sims/bin/python -m sims.experiments.erasure --noise gen3 --check
    .venv-sims/bin/python -m sims.experiments.erasure --noise gen3 --decoders heralded bposd pymatching
(run from ion-estimator/). Nothing is written over.
"""

from __future__ import annotations

import argparse
import dataclasses
import datetime
import itertools
import math
import random
import sys
from pathlib import Path

import numpy as np
import yaml

from ..decoders import _pieces, herald_detectors
from ..fit import rate
from ..memory import memory_circuit
from ..sample import BP, collect, collect_bp, task
from .memory import FITS, ROOT, _commit, make_noise

P_SIM = 2e-3
X_DEFAULT = (0.0, 0.1, 0.3, 1.0, 3.0)        # decision 72.3
D_DEFAULT = (3, 5, 7, 9)


def erasure_noise(kind: str, p: float, x: float):
    nz, hw = make_noise(kind, p)
    return dataclasses.replace(nz, p_erase=x * nz.p_2q), hw


def tasks(kind: str, p: float, ds, xs, decoder: str):
    for d in ds:
        for x in xs:
            nz, _ = erasure_noise(kind, p, x)
            for basis in "ZX":
                c = memory_circuit(d, 3 * d, basis, nz)
                yield task(c, whole_faults=decoder in BP, lenient=decoder == "heralded",
                           experiment="erasure", noise=kind, p=p, d=d, x=x, basis=basis, rounds=3 * d)


def factors(rows, decoder: str) -> dict:
    """{d: [(x, p_L per round, sigma, F, sigma_F)]} for one decoder; points without errors are left out."""
    by: dict = {}
    for r in rows:
        if r["decoder"] == decoder:
            by.setdefault((r["d"], r["x"]), {})[r["basis"]] = r
    pl: dict = {}
    for (d, x), b in by.items():
        if set(b) != {"Z", "X"} or b["Z"]["errors"] + b["X"]["errors"] == 0:
            continue
        (z, sz), (xx, sx) = (rate(b[k]["errors"], b[k]["shots"], b[k]["rounds"]) for k in "ZX")
        pl.setdefault(d, {})[x] = (z + xx, math.hypot(sz, sx))
    out = {}
    for d, pts in sorted(pl.items()):
        if 0.0 not in pts:
            continue
        p0, s0 = pts[0.0]
        out[d] = [(x, p, s, p / p0, (p / p0) * math.hypot(s / p, s0 / p0)) for x, (p, s) in sorted(pts.items())]
    return out


# ---- stage 3.1: erasure patterns ------------------------------------------------------------------------

def herald_faults(dem) -> dict[int, list[tuple[frozenset, frozenset]]]:
    """Per herald: the (detectors, observables) of each of its outcomes, herald detector included."""
    heralds = set(herald_detectors(dem))
    out: dict[int, list] = {}
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        dets, obs = set(), set()
        for d_, o_ in _pieces(inst):
            dets ^= d_
            obs ^= o_
        hs = dets & heralds
        if len(hs) == 1:
            out.setdefault(next(iter(hs)), []).append((frozenset(dets), frozenset(obs)))
    return out


def check_patterns(kind: str, p: float, d: int, x: float, exhaustive: int, samples: int, seed: int = 1) -> dict:
    """Decode erasure-only patterns with the full model. Up to `exhaustive` locations: every set of distinct
    heralds and every combination of their outcomes; from there to d − 1: `samples` random patterns."""
    from ..decoders import CorrelatedMatching
    out = {"d": d, "x": x, "by_size": {}}
    for basis in "ZX":
        nz, _ = erasure_noise(kind, p, x)
        c = memory_circuit(d, d, basis, nz)
        dem = c.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
        dec = CorrelatedMatching().compile_decoder_for_dem(dem=dem)
        hf = herald_faults(dem)
        hs = sorted(hf)
        n_det, n_obs = dem.num_detectors, dem.num_observables
        rng = random.Random(seed)

        def patterns(k):
            if k <= exhaustive:
                for combo in itertools.combinations(hs, k):
                    yield from itertools.product(*(hf[h] for h in combo))
            else:
                for _ in range(samples):
                    yield tuple(rng.choice(hf[h]) for h in rng.sample(hs, k))

        for k in range(1, d):
            n = bad = 0
            batch_d, batch_o = [], []

            def flush():
                nonlocal bad
                if not batch_d:
                    return
                dets = np.zeros((len(batch_d), n_det), dtype=np.uint8)
                obs = np.zeros((len(batch_d), n_obs), dtype=np.uint8)
                for i, (ds_, os_) in enumerate(zip(batch_d, batch_o)):
                    dets[i, list(ds_)] = 1
                    obs[i, list(os_)] = 1
                packed = np.packbits(dets, axis=1, bitorder="little")
                pred = np.unpackbits(dec.decode_shots_bit_packed(bit_packed_detection_event_data=packed),
                                     axis=1, bitorder="little")[:, :n_obs]
                bad += int(np.any(pred != obs, axis=1).sum())
                batch_d.clear()
                batch_o.clear()

            for pat in patterns(k):
                ds_, os_ = set(), set()
                for dd, oo in pat:
                    ds_ ^= dd
                    os_ ^= oo
                batch_d.append(ds_)
                batch_o.append(os_)
                n += 1
                if len(batch_d) >= 20000:
                    flush()
            flush()
            e = out["by_size"].setdefault(k, {"patterns": 0, "wrong": 0,
                                               "mode": "all" if k <= exhaustive else "sampled"})
            e["patterns"] += n
            e["wrong"] += bad
        out.setdefault("heralds", {})[basis] = len(hs)
    out["passed"] = all(e["wrong"] == 0 for e in out["by_size"].values())
    return out


# ---- output -----------------------------------------------------------------------------------------------

def stamped(name: str, fits_dir) -> Path:
    folder = Path(fits_dir) if fits_dir else FITS
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"{name}_{datetime.datetime.now():%Y%m%d_%H%M%S}.yaml"
    while path.exists():
        path = path.with_name(path.stem + "x.yaml")
    return path


def show(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="gen3", help="uniform, or gen0 ... gen6")
    ap.add_argument("--p", type=float, default=P_SIM, help="scaled two-qubit error of the simulation")
    ap.add_argument("--d", type=int, nargs="+", default=list(D_DEFAULT))
    ap.add_argument("--x", type=float, nargs="+", default=list(X_DEFAULT), help="p_e / p_2q values (0 is added)")
    ap.add_argument("--decoders", nargs="+", default=["heralded"], choices=("heralded", "pymatching", "heralded_exact") + BP)
    ap.add_argument("--bp-max-d", type=int, default=5)
    ap.add_argument("--bp-max-shots", type=int, default=300_000)
    ap.add_argument("--bp-budget", type=float, default=300.0)
    ap.add_argument("--max-shots", type=int, default=20_000_000)
    ap.add_argument("--max-errors", type=int, default=1000)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--check", action="store_true", help="stage 3.1: erasure-only patterns, no sampling")
    ap.add_argument("--check-x", type=float, default=1.0, help="x of the model the check decodes with")
    ap.add_argument("--check-exhaustive", type=int, default=2, help="all patterns up to this many locations")
    ap.add_argument("--check-samples", type=int, default=200_000, help="random patterns per larger size")
    ap.add_argument("--fits-dir", default=None)
    ap.add_argument("--results-prefix", default="")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    xs = sorted(set(a.x) | {0.0})

    if a.check:
        res = {"experiment": "erasure-only patterns (run plan stage 3.1, decision 72.2)", "noise": a.noise,
               "p_sim": a.p, "decoder": "heralded", "rounds": "d", "provenance":
               {"date": datetime.date.today().isoformat(), "commit": _commit()}, "distances": {}}
        for d in a.d:
            r = check_patterns(a.noise, a.p, d, a.check_x, a.check_exhaustive, a.check_samples)
            res["distances"][d] = r
            for k, e in r["by_size"].items():
                print(f"d = {d}  {k} erased ({e['mode']}): {e['wrong']} wrong of {e['patterns']}")
        res["passed"] = all(r["passed"] for r in res["distances"].values())
        path = stamped(f"erasure_check_{a.noise}", a.fits_dir)
        path.write_text(yaml.safe_dump(res, sort_keys=False))
        print(f"{'PASSED' if res['passed'] else 'FAILED'}; wrote {show(path)}")
        return 0 if res["passed"] else 1

    rows = []
    for dec in a.decoders:
        name = f"{a.results_prefix}erasure_{a.noise}_p{a.p:g}_{dec}"
        if dec in BP:
            ds = [d for d in a.d if d <= a.bp_max_d]
            rows += collect_bp(tasks(a.noise, a.p, ds, xs, dec), dec, a.bp_budget, a.bp_max_shots, a.max_errors,
                               name=name, workers=a.workers, progress=not a.quiet)
        else:
            ds = [d for d in a.d if dec != "heralded_exact" or d <= a.bp_max_d]
            rows += collect(tasks(a.noise, a.p, ds, xs, dec), [dec], a.max_shots, a.max_errors, name=name,
                            workers=a.workers, progress=not a.quiet)

    _, hw = make_noise(a.noise, a.p)
    out = {"experiment": "heralded erasure on memory (decision 72.3)", "noise": a.noise,
           "p_sim": a.p, "p_2q": getattr(hw, "p_2q", a.p), "rounds": "3d", "bases": "Z + X",
           "factor": "F = p_L(p_2q, p_e) / p_L(p_2q, 0) per round, x = p_e / p_2q, within one decoder",
           "decoder_of_record": "heralded",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(),
                          "x": xs, "distances": list(a.d), "decoders": list(a.decoders),
                          "note": "F measured at p_sim is used at the chip's p_2q (x is kept by the scaling)"},
           "decoders": {}, "distances": {}}
    for dec in a.decoders:
        fs = factors(rows, dec)
        out["decoders"][dec] = {int(d): [{"x": x, "p_L": p, "err": s, "F": f, "F_err": sf}
                                         for x, p, s, f, sf in pts] for d, pts in fs.items()}
        for d, pts in fs.items():
            assumed = "  ".join(f"{(1 + x) ** ((d + 1) / 2):.3g}" for x, *_ in pts)
            print(f"[{dec}] d = {d}: F = " + "  ".join(f"{f:.3g}±{sf:.1g}" for _, _, _, f, sf in pts)
                  + f"   (unknown-error formula {assumed})")
    rec = out["decoders"].get("heralded") or {}
    for d, pts in rec.items():
        if len(pts) == len(xs):                      # every x measured: the estimator's table
            out["distances"][d] = {"x": [q["x"] for q in pts], "factor": [q["F"] for q in pts]}
    path = stamped(f"erasure_{a.noise}", a.fits_dir)
    path.write_text(yaml.safe_dump(out, sort_keys=False))
    print(f"wrote {show(path)}")
    fixed = path.parent / f"erasure_{a.noise}.yaml"
    if out["distances"] and not fixed.exists():
        fixed.write_text(yaml.safe_dump(out, sort_keys=False))
        print(f"wrote {show(fixed)} (the estimator's table)")
    elif out["distances"]:
        print(f"{show(fixed)} exists: not written over")
    return 0


if __name__ == "__main__":
    sys.exit(main())
