#!/usr/bin/env python3
"""Cultivation, first stage (experiment 8), from the published circuits with our noise.

The estimator's cultivation factory uses one published table (attempts per state, output error) at
p = 1e-3, unscaled. Here the published circuits of the first stage (injection and cultivation in the
small code, d1 = 3) are run with a generation's noise, S standing in for T as in the paper. Every
shot with a fired check is thrown away, so there is nothing to decode:

    discard    share of attempts thrown away, simulated at the generation's own error rates
               (attempts per state = 1 / (1 - discard))
    error      share of kept shots with the wrong logical value. Far too small to sample at a
               generation's own rates: it is sampled where the two-qubit error is `--p` and the
               constant C of  error = C · p_2q^3  (three faults are needed) is fitted and read back.

Not covered: the second stage (growing the state into a large code and leaving it), which the paper
decodes with its own decoder and a confidence cut; and the d1 = 5 variant, whose first-stage circuits
are not in the record on their own. So this replaces the first-stage part of the table only.

    .venv-sims/bin/python -m sims.experiments.cultivation --noise gen3
(run from ion-estimator/; needs sims/external, see sims/published.py). Writes configs/fits/cultivation_<noise>.yaml.
"""

from __future__ import annotations

import argparse
import datetime
import math
import sys

from .. import published
from ..renoise import renoise
from ..sample import collect, task
from .memory import _commit, add_common, make_noise, write_fit

VARIANTS = {"unitary": ("for_intercept_sampling", "inject[unitary]+cultivate"),
            "bell": ("for_perfectionist_decoding", "inject[bell]+cultivate"),
            "teleport": ("for_perfectionist_decoding", "inject[teleport]+cultivate")}


def source(variant: str):
    folder, c = VARIANTS[variant]
    return published.load("cultivation", folder=folder, p="0.001", c=c)


def tasks(kind: str, ps, variants, t_wait: float, own: bool):
    """Tasks at the sampled error rates, and (own) at the generation's own rates for the discard share."""
    for v in variants:
        src = source(v)
        points = [(p, False) for p in ps]
        if own and kind != "uniform":
            _, hw = make_noise(kind, 1e-3)
            points.append((hw.p_2q, True))
        for p, is_own in points:
            nz, _ = make_noise(kind, p)
            c = renoise(src, nz, t_wait)
            yield task(c, postselect=published.postselection_mask(c), experiment="cultivation", noise=kind, variant=v,
                       p=p, own=is_own, t_wait=t_wait)


def fit_cubic(points) -> tuple[float, float] | None:
    """(C, relative error) of error = C p^3 from (p, errors, kept), by pooling the counts:
    C = total errors / sum(kept · p^3), the maximum-likelihood value for rare errors."""
    errors = sum(e for _, e, _ in points)
    weight = sum(k * p ** 3 for p, _, k in points)
    if errors == 0 or weight == 0:
        return None
    return errors / weight, 1 / math.sqrt(errors)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="gen0")
    ap.add_argument("--p", type=float, nargs="+", default=[3e-3, 5e-3, 7e-3])
    ap.add_argument("--variants", nargs="+", default=list(VARIANTS), choices=list(VARIANTS))
    ap.add_argument("--t-wait", type=float, default=0.0, help="extra wait at every measurement layer, seconds")
    ap.add_argument("--decoders", nargs="+", default=["none"], choices=["none"])
    ap.add_argument("--max-shots", type=int, default=200_000_000)
    ap.add_argument("--max-errors", type=int, default=300)
    ap.add_argument("--own-shots", type=int, default=2_000_000, help="shots at the generation's own rates (discard share)")
    ap.add_argument("--bp-budget", type=float, default=300.0, help="unused; accepted for run_fits.sh")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    add_common(ap)
    a = ap.parse_args(argv)

    tag = f"cultivation_{a.noise}" + (f"_wait{a.t_wait:g}" if a.t_wait else "")
    kw = dict(workers=a.workers, progress=not a.quiet)
    rows = collect(tasks(a.noise, a.p, a.variants, a.t_wait, own=False), ["none"], a.max_shots, a.max_errors,
                   name=f"{a.results_prefix}{tag}_sampled", **kw)
    own = collect(tasks(a.noise, [], a.variants, a.t_wait, own=True), ["none"], a.own_shots, 10 ** 9,
                  name=f"{a.results_prefix}{tag}_own", **kw) if a.noise != "uniform" else []
    _, hw = make_noise(a.noise, 1e-3)
    entry = {}
    for v in a.variants:
        pts = [{"p": float(r["p"]), "shots": r["shots"], "discard": r["discards"] / r["shots"],
                "kept": r["shots"] - r["discards"], "errors": r["errors"]} for r in sorted(rows, key=lambda r: r["p"])
               if r["variant"] == v]
        fit = fit_cubic([(q["p"], q["errors"], q["kept"]) for q in pts])
        e = {"sampled": pts}
        if fit:
            e["error_constant"] = {"value": fit[0], "rel_err": fit[1], "law": "error = C * p_2q^3"}
        mine = [r for r in own if r["variant"] == v]
        line = f"{tag} [{v}]"
        if mine:
            disc = mine[0]["discards"] / mine[0]["shots"]
            e["at_generation"] = {"p_2q": hw.p_2q, "discard": disc, "attempts": 1 / (1 - disc)}
            line += f"  at p_2q = {hw.p_2q:.3g}: discard {disc:.4f}, attempts {1 / (1 - disc):.3f}"
            if fit:
                e["at_generation"]["error_extrapolated"] = fit[0] * hw.p_2q ** 3
                line += f", error {fit[0] * hw.p_2q ** 3:.2e} (extrapolated)"
        if fit:
            line += f"   C = {fit[0]:.3g} ± {100 * fit[1]:.0f}%"
        print(line)
        for q in pts:
            print(f"    p = {q['p']:.4g}:  discard {q['discard']:.3f}  errors {q['errors']} of {q['kept']} kept")
        entry[v] = e
    out = {"experiment": "cultivation, first stage (docs/simulation_plan.md, experiment 8)", "noise": a.noise,
           "source": "Gidney, Shutty, Jones 2024, Zenodo record 13777072, circuits with our noise (sims/renoise.py)",
           "covers": "injection and cultivation at d1 = 3, every shot with a fired check discarded; S in place of T",
           "not_covered": ["the second stage (escape into a large code) and its decoding", "d1 = 5"],
           "t_wait": a.t_wait,
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(), "p_sampled": [float(p) for p in a.p]},
           "decoders": {"none": entry}}
    write_fit(out, tag, a.fits_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
