#!/usr/bin/env python3
"""Injection (experiment 6): the error of an injected state, the share of attempts discarded, and the
number of checked rounds worth having.

The estimator takes an injected T state to have error  c_inj · p_2q  (c_inj = 1, chosen). Here a
stand-in state (|0> and |+>) is injected at the corner of a patch (sims/injection.py), attempts with a
fired check in the first rounds are discarded, two further rounds follow and the patch is read out.

    c_inj      error of the kept states / p_2q, the mean of the two stand-in states
    discard    share of attempts thrown away

per protocol, distance and number of checked rounds. The error includes two ordinary rounds at
distance d, which is negligible next to the injection error.

    .venv-sims/bin/python -m sims.experiments.injection --noise gen3
(run from ion-estimator/). Writes configs/fits/injection_<noise>.yaml.
"""

from __future__ import annotations

import argparse
import datetime
import math
import sys

from .. import published
from ..injection import corner_injection_circuit
from ..renoise import renoise
from ..sample import collect, task
from .memory import _commit, add_common, make_noise, write_fit


def _published(kind: str):
    """An injection circuit of the hook-injection record (a d = 15 patch verified by an ideal
    measurement), with our noise. Its post-selected region has size d and lasts `checked_rounds`
    rounds; the injected state is a Y eigenstate, so the basis argument is ignored."""
    def build(d, basis, nz, checked_rounds):
        src = published.load("hook_injection", p="0.001", b=f"{kind}_inject_Y_magic_verify", post_r=checked_rounds, post_d=d)
        c = renoise(src, nz)
        return c, published.postselection_mask(c, published.hook_flag)
    return build


# corner: this package's circuit on the estimator's round. li (corner injection as Gidney built it)
# and hook: the published circuits with our noise, for the comparison of decision 69i.
PROTOCOLS = {"corner": corner_injection_circuit, "li": _published("li"), "hook": _published("hook")}
PUBLISHED = ("li", "hook")


def tasks(kind: str, ps, ds, checked, protocols):
    for p in ps:
        nz, _ = make_noise(kind, p)
        for d in ds:
            for cr in checked:
                for proto in protocols:
                    for basis in ("Y",) if proto in PUBLISHED else "ZX":
                        c, mask = PROTOCOLS[proto](d, basis, nz, cr)
                        yield task(c, postselect=mask, lenient=proto in PUBLISHED, experiment="injection", noise=kind,
                                   protocol=proto, p=p, d=d, checked_rounds=cr, basis=basis)


def summarise(rows) -> list[dict]:
    by: dict = {}
    for r in rows:
        by.setdefault((r["protocol"], r["p"], r["d"], r["checked_rounds"]), {})[r["basis"]] = r
    out = []
    for (proto, p, d, cr), b in sorted(by.items()):
        if set(b) == {"Y"}:                                    # a published circuit: one state, a Y eigenstate
            r = b["Y"]
            kept_y = r["shots"] - r["discards"]
            if kept_y:
                e_y = r["errors"] / kept_y
                out.append({"protocol": proto, "p": float(p), "d": d, "checked_rounds": cr, "c_inj": e_y / p,
                            "c_inj_err": math.sqrt(max(e_y * (1 - e_y), 1 / kept_y ** 2) / kept_y) / p,
                            "discard": r["discards"] / r["shots"]})
            continue
        if set(b) != {"Z", "X"}:
            continue
        kept = {k: b[k]["shots"] - b[k]["discards"] for k in "ZX"}
        if min(kept.values()) == 0:
            continue
        e = {k: b[k]["errors"] / kept[k] for k in "ZX"}
        err = 0.5 * math.sqrt(sum(max(e[k] * (1 - e[k]), 1 / kept[k] ** 2) / kept[k] for k in "ZX"))
        out.append({"protocol": proto, "p": float(p), "d": d, "checked_rounds": cr,
                    "c_inj": (e["Z"] + e["X"]) / 2 / p, "c_inj_err": err / p,
                    "c_inj_Z_state": e["Z"] / p, "c_inj_X_state": e["X"] / p,
                    "discard": sum(b[k]["discards"] for k in "ZX") / sum(b[k]["shots"] for k in "ZX")})
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="uniform")
    ap.add_argument("--p", type=float, nargs="+", default=[5e-4, 1e-3, 2e-3])
    ap.add_argument("--d", type=int, nargs="+", default=[3, 5, 7])
    ap.add_argument("--checked-rounds", type=int, nargs="+", default=[1, 2, 3])
    ap.add_argument("--protocols", nargs="+", default=list(PROTOCOLS), choices=list(PROTOCOLS),
                    help="corner (ours), li and hook (published circuits; they need sims/external, see sims/published.py)")
    ap.add_argument("--use-checked-rounds", type=int, default=2, help="checked rounds whose c_inj is reported as the value to use")
    ap.add_argument("--decoders", nargs="+", default=["pymatching"], choices=["pymatching"])
    ap.add_argument("--max-shots", type=int, default=5_000_000)
    ap.add_argument("--max-errors", type=int, default=5000)
    ap.add_argument("--bp-budget", type=float, default=300.0, help="unused (matching only); accepted for run_fits.sh")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    add_common(ap)
    a = ap.parse_args(argv)

    tag = f"injection_{a.noise}"
    rows = collect(tasks(a.noise, a.p, a.d, a.checked_rounds, a.protocols), ["pymatching"], a.max_shots, a.max_errors,
                   name=f"{a.results_prefix}{tag}_pymatching", workers=a.workers, progress=not a.quiet)
    pts = summarise(rows)
    entry = {"points": pts}
    for proto in a.protocols:
        use = [q for q in pts if q["protocol"] == proto and q["checked_rounds"] == a.use_checked_rounds]
        if not use:
            continue
        c = sum(q["c_inj"] for q in use) / len(use)
        entry[proto] = {"c_inj": {"value": c, "err": (max(q["c_inj"] for q in use) - min(q["c_inj"] for q in use)) / 2},
                        "checked_rounds": a.use_checked_rounds,
                        "discard_by_d": {d: sum(q["discard"] for q in use if q["d"] == d) / max(1, sum(1 for q in use if q["d"] == d))
                                         for d in sorted({q["d"] for q in use})}}
        print(f"{tag} [{proto}]  c_inj = {c:.3g} with {a.use_checked_rounds} checked rounds (estimator: 1)")
        for q in [q for q in pts if q["protocol"] == proto]:
            states = f"(|0>: {q['c_inj_Z_state']:.2f}, |+>: {q['c_inj_X_state']:.2f})  " if "c_inj_Z_state" in q else ""
            print(f"    p = {q['p']:.4g}  d = {q['d']}  checked {q['checked_rounds']}:  c_inj = {q['c_inj']:.2f} "
                  f"{states}discard {q['discard']:.3f}")
    out = {"experiment": "injection (docs/simulation_plan.md, experiment 6)", "noise": a.noise,
           "stand_in": "corner: |0> and |+> injected in place of the T state, c_inj their mean; li, hook: a Y eigenstate",
           "d_means": "corner: the patch distance; li, hook: the size of the post-selected region of a d = 15 patch",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(),
                          "p_sampled": [float(p) for p in a.p], "distances": list(a.d)},
           "decoders": {"pymatching": entry}}
    write_fit(out, tag, a.fits_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
