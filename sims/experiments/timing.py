#!/usr/bin/env python3
"""Decode-time measurement (experiment 10), at a generation's own error rates.

Per decoder: seconds per round of one patch's memory (N = d²), and of two patches joined by a CNOT
every round, decoded together (N = 2d²). A fit of  t = α·N^β  gives the growth β; α is the speed of
this software on this machine, not of a real decoder.

    .venv-sims/bin/python -m sims.experiments.timing --noise gen3
(run from ion-estimator/; one core, a few minutes). Writes configs/fits/timing_<noise>.yaml.
"""

from __future__ import annotations

import argparse
import datetime
import platform
import sys

import yaml

from ..cnot import cnot_circuit
from ..memory import memory_circuit
from ..sample import BP
from ..timing import decode_seconds, fit_scaling
from .memory import _commit, add_common, make_noise, write_fit

MEMORY_DECODERS = ("pymatching",) + BP
JOINT_DECODERS = ("ordered",) + BP


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--noise", default="gen0")
    ap.add_argument("--scale", type=float, default=1.0, help="error rates x this factor (1 = the generation's own)")
    ap.add_argument("--d", type=int, nargs="+", default=[3, 5, 7, 9])
    ap.add_argument("--bp-max-d", type=int, default=5, help="largest distance timed with the belief-propagation decoders")
    ap.add_argument("--shots", type=int, default=20_000)
    ap.add_argument("--bp-shots", type=int, default=500)
    ap.add_argument("--decoders", nargs="+", default=None, help="default: all")
    add_common(ap)
    a = ap.parse_args(argv)
    if a.noise == "uniform":
        raise SystemExit("give a generation: timing is taken at a machine's own error rates")
    _, hw = make_noise(a.noise, 1e-3)
    nz, _ = make_noise(a.noise, a.scale * hw.p_2q)

    out = {"experiment": "decode time (docs/simulation_plan.md, experiment 10)", "noise": a.noise, "scale": a.scale,
           "formula": "t_decode = alpha * N^beta seconds per round; N = d^2 per patch decoded together",
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit(), "machine": platform.processor() or platform.machine(),
                          "note": "one core, software decoders; alpha is not a real decoder's speed"},
           "decoders": {}}
    for dec in a.decoders or sorted(set(MEMORY_DECODERS + JOINT_DECODERS)):
        entry = {"memory": [], "joint": []}
        shots = a.bp_shots if dec in BP else a.shots
        ds = [d for d in a.d if dec not in BP or d <= a.bp_max_d]
        for d in ds:
            rounds = 3 * d
            if dec in MEMORY_DECODERS:
                t = decode_seconds(memory_circuit(d, rounds, "Z", nz), dec, shots, whole_faults=dec in BP) / rounds
                entry["memory"].append({"d": d, "N": d * d, "seconds_per_round": t})
            if dec in JOINT_DECODERS:
                t = decode_seconds(cnot_circuit(d, rounds, "Z", nz), dec, shots, whole_faults=True) / (rounds + 1)
                entry["joint"].append({"d": d, "N": 2 * d * d, "seconds_per_round": t})
        for kind in ("memory", "joint"):
            pts = [(q["N"], q["seconds_per_round"]) for q in entry[kind]]
            if len(pts) >= 2:
                alpha, beta = fit_scaling(pts)
                entry[f"{kind}_fit"] = {"alpha": alpha, "beta": beta}
                print(f"timing_{a.noise} [{dec}, {kind}]  t = {alpha:.3g} s x N^{beta:.2f}   "
                      + "  ".join(f"d={q['d']}: {q['seconds_per_round'] * 1e6:.3g} us" for q in entry[kind]))
        out["decoders"][dec] = {k: v for k, v in entry.items() if v}
    write_fit(out, f"timing_{a.noise}" if a.scale == 1 else f"timing_{a.noise}_x{a.scale:g}", a.fits_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
