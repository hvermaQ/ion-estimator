#!/usr/bin/env python3
"""CNOT chains over three patches (experiment 4): how many patches must be decoded together.

Patterns, one step = the pattern's two CNOTs, then a round on all three patches:

    line      A -> B, then B -> C     errors travel the whole chain within one step
    fanout    A -> B, A -> C          one patch feeds two
    none      no CNOT                 three memories, the reference

Each is decoded with ordered matching in two ways: all three patches together, and in pairs (a
fault's copies followed only between patches joined directly by a CNOT). Reported per (p, d): the
failure probability per step (any of the three logical values wrong), its ratio to the reference,
and the ratio of pairs to all together. The estimator assumes two patches are decoded together.

    .venv-sims/bin/python -m sims.experiments.chain --noise gen3
(run from ion-estimator/). Writes configs/fits/chain_<noise>.yaml.
"""

from __future__ import annotations

import argparse
import datetime
import sys

from ..decoders import OrderedMatching
from ..fit import rate
from ..gadgets import LINKS, chain_circuit
from ..sample import collect, task
from .memory import _commit, add_common, make_noise, write_fit


def tasks(kind: str, ps, ds, pattern: str):
    for p in ps:
        nz, _ = make_noise(kind, p)
        for d in ds:
            for basis in "ZX":
                yield task(chain_circuit(d, 3 * d, basis, nz, pattern), whole_faults=True, experiment="chain",
                           noise=kind, pattern=pattern, p=p, d=d, basis=basis, steps=3 * d)


def per_step(rows) -> dict:
    """{(p, d): (failure per step, sigma)}: Z-basis plus X-basis runs."""
    by: dict = {}
    for r in rows:
        by.setdefault((r["p"], r["d"]), {})[r["basis"]] = r
    out = {}
    for key, b in by.items():
        if set(b) == {"Z", "X"} and min(b["Z"]["errors"], b["X"]["errors"]) > 0:
            (z, sz), (x, sx) = (rate(b[k]["errors"], b[k]["shots"], b[k]["steps"]) for k in "ZX")
            out[key] = (z + x, (sz ** 2 + sx ** 2) ** 0.5)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="uniform")
    ap.add_argument("--p", type=float, nargs="+", default=[1e-3, 2e-3, 3e-3])
    ap.add_argument("--d", type=int, nargs="+", default=[3, 5])
    ap.add_argument("--decoders", nargs="+", default=["ordered"], choices=["ordered"])
    ap.add_argument("--max-shots", type=int, default=5_000_000)
    ap.add_argument("--max-errors", type=int, default=2000)
    ap.add_argument("--bp-budget", type=float, default=300.0, help="unused (matching only); accepted for run_fits.sh")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    add_common(ap)
    a = ap.parse_args(argv)

    tag = f"chain_{a.noise}"
    kw = dict(max_shots=a.max_shots, max_errors=a.max_errors, workers=a.workers, progress=not a.quiet)
    ref = per_step(collect(tasks(a.noise, a.p, a.d, "none"), ["ordered"], name=f"{a.results_prefix}{tag}_none", **kw))
    entry = {"reference": [{"p": float(p), "d": d, "per_step": v, "err": s} for (p, d), (v, s) in sorted(ref.items())]}
    for pattern in ("line", "fanout"):
        together = per_step(collect(tasks(a.noise, a.p, a.d, pattern), ["ordered"],
                                    name=f"{a.results_prefix}{tag}_{pattern}_together", **kw))
        pairs = per_step(collect(tasks(a.noise, a.p, a.d, pattern), ["ordered_pairs"],
                                 extra_decoders={"ordered_pairs": OrderedMatching(LINKS[pattern])},
                                 name=f"{a.results_prefix}{tag}_{pattern}_pairs", **kw))
        pts = []
        for key in sorted(together):
            t, st = together[key]
            q = {"p": float(key[0]), "d": key[1], "together": t, "together_err": st}
            if key in ref:
                q["together_over_reference"] = t / ref[key][0]
            if key in pairs:
                q["pairs"], q["pairs_over_together"] = pairs[key][0], pairs[key][0] / t
            pts.append(q)
        entry[pattern] = pts
        worst = max((q.get("pairs_over_together", 1.0) for q in pts), default=1.0)
        print(f"{tag} [{pattern}]  decoding in pairs / all together: up to {worst:.3g}x the error")
        for q in pts:
            print(f"    p = {q['p']:.4g}  d = {q['d']}:  per step {q['together']:.2e}"
                  + (f"  ({q['together_over_reference']:.2f}x three memories)" if "together_over_reference" in q else "")
                  + (f"  in pairs {q['pairs']:.2e} ({q['pairs_over_together']:.2f}x)" if "pairs" in q else ""))
    out = {"experiment": "CNOT chains over three patches (docs/simulation_plan.md, experiment 4)", "noise": a.noise,
           "steps": "3d", "bases": "Z + X", "failure": "any of the three logical values wrong, per step",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(),
                          "p_sampled": [float(p) for p in a.p], "distances": list(a.d)},
           "decoders": {"ordered": entry}}
    write_fit(out, tag, a.fits_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
