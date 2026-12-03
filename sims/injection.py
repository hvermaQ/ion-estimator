"""Corner injection of a single-qubit state into a patch (experiment 6; Li 2015, Lao and Criger 2022).

The state to inject sits on the corner data qubit (0, 0). The other data qubits start in a product
state chosen so that the patch's logical operators reduce to that one qubit:

    logical Z = Z on row 0      -> the rest of row 0 starts in |0>
    logical X = X on column 0   -> the rest of column 0 starts in |+>
    elsewhere                   -> |0> above the diagonal (j >= i), |+> below

      j →   0    1    2
    i=0    |ψ>  |0>  |0>
    i=1    |+>  |0>  |0>
    i=2    |+>  |+>  |0>

The first round turns this into the encoded state. Until then the corner qubit is unprotected: an
error on it is a logical error. Checks whose value is fixed by the product state (Z checks inside the
|0> region, X checks inside the |+> region, never touching the corner) are compared in the first
round, and all checks between the first rounds; an attempt in which any of these fires is thrown away
(post-selection over `checked_rounds` rounds). Later rounds are decoded as usual.

Stim cannot hold a T state, so |ψ> is |0> (basis "Z") or |+> (basis "X"); the logical value read out
at the end should then be 0. The T state lies between such states.
"""

from __future__ import annotations

import numpy as np
import stim

from .noise import Noise
from .surface import Builder, Patch


def start_basis(i: int, j: int) -> str:
    """Basis of data qubit (i, j) other than the corner."""
    return "Z" if j >= i else "X"


def corner_injection_circuit(d: int, basis: str, noise: Noise, checked_rounds: int = 2, rounds_after: int = 2,
                             t_wait: float = 0.0) -> tuple[stim.Circuit, np.ndarray]:
    """Returns the circuit and the post-selection mask (bit-packed over detectors, for sinter)."""
    if basis not in ("Z", "X"):
        raise ValueError("basis must be Z or X")
    if checked_rounds < 1 or rounds_after < 0:
        raise ValueError("at least one checked round")
    p = Patch(d)
    b = Builder(noise)
    for q, xy in p.coords():
        b.c.append("QUBIT_COORDS", [q], list(xy))
    corner = p.data(0, 0)
    start = {p.data(i, j): start_basis(i, j) for i in range(d) for j in range(d)}
    start[corner] = basis
    b.reset([q for q, s in start.items() if s == "Z"], "Z")
    b.reset([q for q, s in start.items() if s == "X"], "X")
    b.op("DEPOLARIZE1", [corner], noise.p_1q)                # the rotation that writes the state

    def fixed(st) -> bool:
        sup = [q for q in st.data if q is not None]
        return (0, 0) not in sup and all(start[p.data(*q)] == st.kind for q in sup)

    n_det, selected = 0, []
    total = checked_rounds + rounds_after
    t_between = t_wait + noise.t_visit_fixed
    for r in range(total):
        b.wait([p], t_between)
        b.round_gates([p])
        b.measure_helpers([p], r)
        for s, st in enumerate(p.stabs):
            xyz = (2 * st.plaquette[1], 2 * st.plaquette[0], r)
            if r == 0:
                if not fixed(st):
                    continue
                b.detector([(p.name, s, 0)], xyz)
            else:
                b.detector([(p.name, s, r), (p.name, s, r - 1)], xyz)
            if r < checked_rounds:
                selected.append(n_det)
            n_det += 1
        b.c.append("TICK")
    b.measure(p.data_qubits, [("data", q) for q in p.data_qubits], basis)
    for s, st in enumerate(p.stabs):
        if st.kind == basis:
            b.detector([("data", q) for q in p.support(s)] + [(p.name, s, total - 1)],
                       (2 * st.plaquette[1], 2 * st.plaquette[0], total))
            n_det += 1
    b.observable([("data", q) for q in p.logical(basis)])
    mask = np.zeros(n_det, dtype=np.uint8)
    mask[selected] = 1
    return b.c, np.packbits(mask, bitorder="little")
