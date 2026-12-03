#!/usr/bin/env python3
"""In-place Y-state preparation and readout (experiment 9), from the published circuits with our noise.

The estimator takes the error of an in-place Y operation to be the memory error over floor(d/2) + 2
rounds. The published experiment (Gidney 2023) prepares a patch in the Y basis in place, idles d
rounds and reads it out in the Y basis in place: two in-place operations around a memory. Compared
with the same record's Z and X memory circuits (d rounds):

    excess             error(Y) - memory error            the two in-place operations together
    rounds_equivalent  excess / 2 / (memory error per round)   one operation, in rounds of memory

`rb` is the record's number of padding rounds around each operation (more rounds, fewer errors).
Decoders: "pymatching" (plain matching; a few faults of these circuits do not split into pairs of checks
and are treated approximately), "correlated" (PyMatching's correlated matching, as the paper used; the
decoder of record from v1.9, design decision 74b) and "bposd" (v1.9's comparison, d <= --bp-max-d). The
tasks carry faults split into edges where Stim can split them; belief propagation reads them whole.

    .venv-sims/bin/python -m sims.experiments.ystate --noise gen3 --decoders correlated pymatching bposd
(run from ion-estimator/; needs sims/external, see sims/published.py). Writes a new file
configs/fits/ystate_<noise>_<date>_<time>.yaml (decision 74c), or configs/fits/ystate_<noise>.yaml with
--no-stamp, adding to the decoders already there.
"""

from __future__ import annotations

import argparse
import datetime
import sys

from .. import published
from ..renoise import renoise
from ..sample import collect, collect_bp, task
from .memory import _commit, add_common, make_noise, write_fit


def tasks(kind: str, ps, ds, rbs):
    for p in ps:
        nz, _ = make_noise(kind, p)
        for d in ds:
            for b, rb in [("Z", 0), ("X", 0)] + [("Y", rb) for rb in rbs]:
                try:
                    src = published.load("inplace_y", p="0.001", d=d, r=d, b=b, rb=rb)
                except LookupError:
                    continue
                yield task(renoise(src, nz), lenient=True, experiment="ystate", noise=kind, p=p, d=d, b=b, rb=rb)


def summarise(rows) -> list[dict]:
    e = {(r["p"], r["d"], r["b"], r["rb"]): r["errors"] / r["shots"] for r in rows if r["shots"]}
    out = []
    for (p, d, b, rb), y in sorted(e.items()):
        if b != "Y" or (p, d, "Z", 0) not in e or (p, d, "X", 0) not in e:
            continue
        mem = (e[p, d, "Z", 0] + e[p, d, "X", 0]) / 2
        q = {"p": float(p), "d": d, "rb": rb, "error_Y": y, "error_memory": mem, "excess": y - mem,
             "assumed_rounds": d // 2 + 2}
        if mem > 0:
            q["rounds_equivalent"] = (y - mem) / 2 / (mem / d)
        out.append(q)
    return out


def best_per_distance(pts) -> dict:
    """Per distance, the point with the fewest rounds equivalent (the best padding rb)."""
    best = {}
    for q in pts:
        if "rounds_equivalent" in q and (q["d"] not in best or q["rounds_equivalent"] < best[q["d"]]["rounds_equivalent"]):
            best[q["d"]] = q
    return best


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="uniform")
    ap.add_argument("--p", type=float, nargs="+", default=[1e-3, 2e-3, 3e-3])
    ap.add_argument("--d", type=int, nargs="+", default=[3, 5, 7])
    ap.add_argument("--rb", type=int, nargs="+", default=[0, 1, 2, 4])
    ap.add_argument("--decoders", nargs="+", default=["pymatching"], choices=["pymatching", "correlated", "bposd"])
    ap.add_argument("--max-shots", type=int, default=20_000_000)
    ap.add_argument("--max-errors", type=int, default=2000)
    ap.add_argument("--bp-budget", type=float, default=300.0,
                    help="seconds of decoding per task for bposd (caps its shots)")
    ap.add_argument("--bp-max-d", type=int, default=5)
    ap.add_argument("--bp-max-shots", type=int, default=200_000)
    ap.add_argument("--no-stamp", action="store_true",
                    help="write configs/fits/ystate_<noise>.yaml (adding to it) instead of a new timestamped file")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    add_common(ap)
    a = ap.parse_args(argv)

    tag = f"ystate_{a.noise}"
    out = {"experiment": "in-place Y basis (docs/simulation_plan.md, experiment 9)", "noise": a.noise,
           "source": "Gidney 2023, Zenodo record 7487893, circuits with our noise (sims/renoise.py)",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(),
                          "p_sampled": [float(p) for p in a.p], "distances": list(a.d), "rb": list(a.rb)},
           "decoders": {}}
    for dec in a.decoders:
        name = f"{a.results_prefix}{tag}_{dec}"
        if dec == "bposd":
            ds = [d for d in a.d if d <= a.bp_max_d]
            rows = collect_bp(tasks(a.noise, a.p, ds, a.rb), dec, a.bp_budget, a.bp_max_shots, a.max_errors,
                              name=name, workers=a.workers, progress=not a.quiet)
        else:
            rows = collect(tasks(a.noise, a.p, a.d, a.rb), [dec], a.max_shots, a.max_errors, name=name,
                           workers=a.workers, progress=not a.quiet)
        pts = summarise(rows)
        best = best_per_distance(pts)
        print(f"{tag} [{dec}]  one in-place Y operation, in rounds of memory error (assumed: floor(d/2) + 2):")
        for q in pts:
            print(f"    p = {q['p']:.4g}  d = {q['d']}  rb = {q['rb']}:  Y {q['error_Y']:.2e}  memory {q['error_memory']:.2e}"
                  + (f"  -> {q['rounds_equivalent']:.1f} rounds (assumed {q['assumed_rounds']})" if "rounds_equivalent" in q else ""))
        out["decoders"][dec] = {"points": pts,
                                "rounds_equivalent_best": {d: q["rounds_equivalent"] for d, q in sorted(best.items())}}
    write_fit(out, tag, a.fits_dir, stamp=not a.no_stamp)
    return 0


if __name__ == "__main__":
    sys.exit(main())
