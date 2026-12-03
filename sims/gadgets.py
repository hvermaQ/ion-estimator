"""Circuits built from several patches (multi.py): the T gadget with a stand-in state, and CNOT chains.

T gadget (experiment 5; the estimator's decision 11). Data patch D, helper patch M:

    visit {D, M}: CNOT D -> M, a buffer round on both, M read out in Z        (round 1 of D)
    D's next visits: one round each                                           (rounds 2 ... k)
    the decoder settles M's value from everything up to D's round k

Stim cannot hold a T state, so M starts in |0> like D: its correct value is then known (0), and how
often the decoded value is wrong depends only on how errors flow through the CNOT and the readout,
which is the same for any state in M. The circuit stops after D's round k without reading D: that is
all the decoder has when it must decide. k = 0: no buffer round, M read out right after the CNOT.

CNOT chains (experiment 4): three patches, a line (A -> B, B -> C) or a fan-out (A -> B, A -> C),
one CNOT step per round.
"""

from __future__ import annotations

import stim

from .multi import Sim
from .noise import Noise


def t_gadget_circuit(d: int, k: int, noise: Noise, rounds_before: int = 2, t_wait: float = 0.0) -> stim.Circuit:
    """Observable 0: the helper's logical Z value, decoded with k rounds of the data patch after the CNOT."""
    if k < 0 or rounds_before < 1:
        raise ValueError("k >= 0 and at least one round before the gadget")
    s = Sim(d, noise, t_wait)
    s.add_patch("D", "Z")
    s.add_patch("M", "Z")
    for _ in range(rounds_before):
        s.round(["D", "M"])
    s.wait(["D", "M"])
    s.cnot("D", "M")
    if k >= 1:
        s.round(["D", "M"], wait=False)                 # the buffer round
    s.measure_out("M", "Z")
    for _ in range(k - 1):
        s.round(["D"])
    return s.circuit


CHAINS = {"line": (("A", "B"), ("B", "C")), "fanout": (("A", "B"), ("A", "C")), "none": ()}
LINKS = {"line": [(0, 1), (1, 2)], "fanout": [(0, 1), (0, 2)]}     # patch pairs joined by a CNOT


def chain_circuit(d: int, steps: int, basis: str, noise: Noise, pattern: str = "line",
                  t_wait: float = 0.0) -> stim.Circuit:
    """Three patches; each step applies the pattern's two CNOTs and then one round on all three.
    `pattern="none"`: the same rounds with no CNOT (three memories). Observables: the three logical values."""
    if pattern not in CHAINS:
        raise ValueError(f"pattern must be one of {sorted(CHAINS)}")
    names = ["A", "B", "C"]
    s = Sim(d, noise, t_wait)
    for n in names:
        s.add_patch(n, basis)
    s.round(names)
    for _ in range(steps):
        s.wait(names)
        for c, t in CHAINS[pattern]:
            s.cnot(c, t)
        s.round(names, wait=False)
    for n in names:
        s.measure_out(n, basis)
    return s.circuit
