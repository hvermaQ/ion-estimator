"""Memory experiment on the estimator's round (experiments 1 and 2 of docs/simulation_plan.md).

One patch is prepared in the Z or X basis, runs `rounds` visits and is read out. A logical error is a
flipped logical Z (basis "Z") or logical X (basis "X"). The estimator's `p_L` is the error of either
kind per round, so the two bases are simulated separately and added.
"""

from __future__ import annotations

import stim

from .noise import Noise
from .surface import Builder, Patch


def memory_circuit(d: int, rounds: int, basis: str, noise: Noise, t_wait: float = 0.0,
                   t_load: float = 0.0) -> stim.Circuit:
    """`t_wait`: time between the end of the patch's previous round and its next visit (the estimator's
    idle time). `t_load`: transport time of the visit (0 for a patch that stays in its zone)."""
    if basis not in ("Z", "X"):
        raise ValueError("basis must be Z or X")
    if rounds < 1:
        raise ValueError("at least one round")
    p = Patch(d)
    b = Builder(noise)
    for q, xy in p.coords():
        b.c.append("QUBIT_COORDS", [q], list(xy))
    b.reset(p.data_qubits, basis)
    t_between = t_wait + t_load + noise.t_visit_fixed
    for r in range(rounds):
        b.wait([p], t_between)
        b.round_gates([p])
        b.measure_helpers([p], r)
        for s, st in enumerate(p.stabs):
            xyz = (2 * st.plaquette[1], 2 * st.plaquette[0], r)
            if r == 0:
                if st.kind == basis:                     # only these checks are fixed by the preparation
                    b.detector([(p.name, s, 0)], xyz)
            else:
                b.detector([(p.name, s, r), (p.name, s, r - 1)], xyz)
        b.c.append("TICK")
    b.measure(p.data_qubits, [("data", q) for q in p.data_qubits], basis)
    for s, st in enumerate(p.stabs):
        if st.kind == basis:
            b.detector([("data", q) for q in p.support(s)] + [(p.name, s, rounds - 1)],
                       (2 * st.plaquette[1], 2 * st.plaquette[0], rounds))
    b.observable([("data", q) for q in p.logical(basis)])
    return b.c
