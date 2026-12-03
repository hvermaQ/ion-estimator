"""Two patches with transversal CNOTs, decoded together (experiment 3 of docs/simulation_plan.md).

A transversal CNOT applies a physical CNOT from each data qubit of patch A (control) to the same data
qubit of patch B (target). It adds one two-qubit layer to the visit and is followed by QEC rounds, as
in the estimator (a round that follows x transversal CNOTs has a lower effective threshold).

The CNOT copies errors: an X error on A spreads to B, a Z error on B spreads to A. The checks follow
the same rule, so the first round after a CNOT compares differently:

    X check s of A (after)  against  X check s of A  and  X check s of B  (before)
    Z check s of B (after)  against  Z check s of B  and  Z check s of A  (before)
    X checks of B and Z checks of A compare as usual.

One fault can therefore fire checks in both patches, which is why the patches are decoded together.

Both patches are prepared and read out in one basis (Z: |00>, X: |++>), for which both logical values
stay fixed under CNOTs. A logical error is a flip of either patch's logical value.
"""

from __future__ import annotations

import stim

from .noise import Noise
from .surface import Builder, Patch


def _tag(patch: Patch, st) -> tuple[int, int]:
    """Detector coordinates 4 and 5: the patch (0 = A, the control; 1 = B, the target) and the kind of
    check (0 = Z, 1 = X). The ordered decoder reads them (decoders.py)."""
    return (0 if patch.name == "A" else 1, 0 if st.kind == "Z" else 1)


def cnot_circuit(d: int, steps: int, basis: str, noise: Noise, rounds_per_cnot: int = 1,
                 with_cnot: bool = True, t_wait: float = 0.0, t_load: float = 0.0,
                 t_before: float = 0.0, refresh: bool = False) -> stim.Circuit:
    """One round, then `steps` steps of (transversal CNOT, `rounds_per_cnot` rounds), then readout.

    `with_cnot=False` gives the reference: the same rounds on the two patches with no CNOT (two memories).
    `t_before`: an extra wait before each step (the patches skipped rounds, decision 71d). `refresh`: a
    round between that wait and the CNOT (the scheduler's refresh); without it the CNOT follows the wait
    directly and the round after the CNOT catches the wait's errors.
    """
    if basis not in ("Z", "X"):
        raise ValueError("basis must be Z or X")
    if steps < 1 or rounds_per_cnot < 1:
        raise ValueError("at least one step and one round per CNOT")
    a = Patch(d, 0, "A")
    b_ = Patch(d, a.n_qubits, "B")
    patches = [a, b_]
    other = {"A": "B", "B": "A"}
    b = Builder(noise)
    for p, x0 in ((a, 0.0), (b_, 2 * d + 4.0)):
        for q, xy in p.coords(x0):
            b.c.append("QUBIT_COORDS", [q], list(xy))
    data = a.data_qubits + b_.data_qubits
    b.reset(data, basis)
    t_between = t_wait + t_load + noise.t_visit_fixed
    r = 0

    def one_round(after_cnot: bool) -> None:
        nonlocal r
        b.round_gates(patches)
        b.measure_helpers(patches, r)
        for p, x0 in ((a, 0), (b_, 2 * d + 4)):
            for s, st in enumerate(p.stabs):
                xyz = (x0 + 2 * st.plaquette[1], 2 * st.plaquette[0], r, *_tag(p, st))
                if r == 0:
                    if st.kind == basis:
                        b.detector([(p.name, s, 0)], xyz)
                    continue
                keys = [(p.name, s, r), (p.name, s, r - 1)]
                # the check that picked up the other patch's check through the CNOT
                if after_cnot and ((p.name == "A" and st.kind == "X") or (p.name == "B" and st.kind == "Z")):
                    keys.append((other[p.name], s, r - 1))
                b.detector(keys, xyz)
        b.c.append("TICK")
        r += 1

    b.wait(patches, t_between)
    one_round(False)
    for _ in range(steps):
        b.wait(patches, t_between + t_before)
        if refresh:
            one_round(False)
            b.wait(patches, t_between)
        if with_cnot:
            pairs = [q for qa, qb in zip(a.data_qubits, b_.data_qubits) for q in (qa, qb)]
            b.op("CX", pairs)
            b.op("DEPOLARIZE2", pairs, noise.p_2q)
            b.op("Z_ERROR", data, noise.idle(noise.t_layer))
            b.c.append("TICK")
        one_round(with_cnot)
        for _ in range(rounds_per_cnot - 1):
            b.wait(patches, t_between)
            one_round(False)
    b.measure(data, [("data", q) for q in data], basis)
    for p, x0 in ((a, 0), (b_, 2 * d + 4)):
        for s, st in enumerate(p.stabs):
            if st.kind == basis:
                b.detector([("data", q) for q in p.support(s)] + [(p.name, s, r - 1)],
                           (x0 + 2 * st.plaquette[1], 2 * st.plaquette[0], r, *_tag(p, st)))
    b.observable([("data", q) for q in a.logical(basis)], 0)
    b.observable([("data", q) for q in b_.logical(basis)], 1)
    return b.c
