#!/usr/bin/env python3
"""15-to-1 fault counting (experiment 7): c_out and c_rej.

Every single patch error is inserted into the 15-to-1 circuit written at the level of whole patches
(sims/distill.py) and classed as rejected, harmful or harmless. No sampling and no noise model: the
counts are a property of the circuit, the same for every generation.

    .venv-sims/bin/python -m sims.experiments.distill          (from ion-estimator/; seconds)
Writes configs/fits/distill_15to1.yaml.
"""

from __future__ import annotations

import argparse
import datetime
import sys

from ..distill import N, OUTPUT, ROUNDS, STEPS, count
from .memory import _commit, add_common, write_fit


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_common(ap)
    a = ap.parse_args(argv)
    c = count()
    harmful = sorted((s, v, p) for (s, v, p), k in c.table.items() if k == "harmful")
    out = {"experiment": "15-to-1 fault counting (docs/simulation_plan.md, experiment 7)",
           "circuit": "RM(1,4) state by four CNOT layers on 16 patches, T on patches 0-14, X readout, four checks",
           "method": "every single patch error (X or Z, after each step) classed with T replaced by nothing and by S; worse outcome taken",
           "limits": ["first order: one patch error per attempt",
                      "the circuit is this package's construction of the transversal 15-to-1, not checked gate by gate against Wan's figure",
                      "the Y-basis readout phase is counted with the measure step"],
           "provenance": {"date": datetime.date.today().isoformat(), "commit": _commit()},
           "c_out": {"value": c.c_out, "of": N, "estimator_bound": 16},
           "c_rej": {"value": c.c_rej, "of": N, "estimator_bound": 0},
           "rounds_per_step": dict(ROUNDS),
           "by_step": {s: {k: float(v) for k, v in c.by_step[s].items()} for s in STEPS},
           "harmful_faults": [{"step": s, "patch": v, "error": p, "output_patch": v == OUTPUT} for s, v, p in harmful],
           "decoders": {}}
    print(f"distill_15to1  c_out = {c.c_out:.3g} (bound 16)   c_rej = {c.c_rej:.3g} (bound 0)")
    for s in STEPS:
        print(f"    {s:8s} " + "  ".join(f"{k} {v:.3f}" for k, v in c.by_step[s].items()))
    print(f"    harmful single errors: {len(harmful)} of {len(c.table)}, "
          f"{sum(1 for _, v, _ in harmful if v == OUTPUT)} of them on the output patch")
    write_fit(out, "distill_15to1", a.fits_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
