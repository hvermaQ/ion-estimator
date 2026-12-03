"""15-to-1 distillation at the level of whole patches: which single patch errors reach the output.

The estimator's factory (Wan's transversal 15-to-1, 16 patches) bounds the damage of a logical error
in one of its patches by  c_out = 16  (every such error reaches the output) and  c_rej = 0  (none is
caught). Here every single patch error is inserted into the circuit and classed:

    rejected   a check fires, the attempt is thrown away
    harmful    no check fires and the output state is wrong
    harmless   no check fires and the output is right

The circuit, on 16 logical qubits numbered 0..15 by four bits:

    prepare    |+> on 15 (1111) and on 7, 11, 13, 14 (three bits set); |0> on the other eleven
    encode     four layers; layer i applies CNOT v -> v without bit i, for every v with bit i set
               (8 CNOTs per layer; the estimator's ENCODE_LAYERS = 4, eight pairs per layer)
    consume    a T gate on each of patches 0..14 (each uses up one input T state)
    measure    patches 0..14 in the X basis; patch 15 is the output
    checks     the parity of the results over {v : v within u} for u = 7, 11, 13, 14 (four checks)
    output     right if X-parity of all results agrees with the output's state

Encoding gives the state whose X stabilizers are the Reed-Muller code RM(1,4): a pair shared between
the output and the 15-qubit code, on which T is transversal.

Stand-in for the T gates (Stim cannot apply T): the circuit is run twice, with T replaced by nothing
and by S. Z errors pass a T gate unchanged, so both runs treat them exactly. An X error is turned by a
T gate into something between X and Y; the two runs give those two ends, and the worse outcome is
taken (harmful over rejected over harmless). With nothing the output is |+>, with S it is a Y
eigenstate, so between them X, Y and Z errors on the output are all seen.

A patch's logical error per round is  p_L = p_X + p_Z  (the two memory bases, about equal), so each
(patch, step) location carries an X fault and a Z fault with weight 1/2 each.
"""

from __future__ import annotations

from dataclasses import dataclass

import stim

N = 16
OUTPUT = 15
PLUS = (15, 7, 11, 13, 14)
CHECKS = (7, 11, 13, 14)
# rounds per step, as the estimator's factories.py: three per encoding layer, consume and measure
STEPS = ("encode1", "encode2", "encode3", "encode4", "consume", "measure")
ROUNDS = {s: 3.0 for s in STEPS}


def within(v: int, u: int) -> bool:
    return v & u == v


def layer_pairs(i: int) -> list[tuple[int, int]]:
    return [(v, v & ~(1 << i)) for v in range(N) if v >> i & 1]


def skeleton(t_as: str, fault: tuple[str, int, str] | None = None) -> stim.Circuit:
    """The circuit with T replaced by nothing ("I") or S ("S"), and one optional fault
    (step, patch, "X" or "Z") placed at the end of that step (for "measure": just before the readout)."""
    c = stim.Circuit()
    c.append("RX", list(PLUS))
    c.append("R", [v for v in range(N) if v not in PLUS])

    def slot(step: str) -> None:
        if fault and fault[0] == step:
            c.append(f"{fault[2]}_ERROR", [fault[1]], 1.0)

    for i in range(4):
        c.append("CX", [q for pair in layer_pairs(i) for q in pair])
        slot(f"encode{i + 1}")
    if t_as == "S":
        c.append("S", list(range(OUTPUT)))
    slot("consume")
    slot("measure")
    c.append("MX", list(range(OUTPUT)))
    c.append("MX" if t_as == "I" else "MY", [OUTPUT])
    for u in CHECKS:
        c.append("DETECTOR", [stim.target_rec(v - N) for v in range(OUTPUT) if within(v, u)])
    c.append("OBSERVABLE_INCLUDE", [stim.target_rec(v - N) for v in range(N)], 0)
    return c


def classify(step: str, patch: int, pauli: str) -> str:
    worst = "harmless"
    for t_as in ("I", "S"):
        det, obs = skeleton(t_as, (step, patch, pauli)).compile_detector_sampler().sample(1, separate_observables=True)
        if det.any():
            worst = "rejected" if worst == "harmless" else worst
        elif obs.any():
            worst = "harmful"
    return worst


@dataclass(frozen=True)
class Count:
    c_out: float                    # of 16: patch errors that reach the output unnoticed
    c_rej: float                    # of 16: patch errors caught by the checks
    by_step: dict                   # step -> {"harmful": .., "rejected": .., "harmless": ..}, as fractions of that step's locations
    table: dict                     # (step, patch, pauli) -> class


def count() -> Count:
    """Class of every single patch error, and c_out, c_rej as the estimator defines them: 16 times the
    share of patch-round errors that are harmful or rejected, the steps weighted by their rounds."""
    for t_as in ("I", "S"):
        skeleton(t_as).detector_error_model()                    # Stim rejects checks or outputs that are not fixed
    table = {(s, v, p): classify(s, v, p) for s in STEPS for v in range(N) for p in "XZ"}
    by_step, tot = {}, {"harmful": 0.0, "rejected": 0.0}
    total_rounds = sum(ROUNDS.values())
    for s in STEPS:
        share = {k: sum(1 for (st, _, _), c in table.items() if st == s and c == k) / (2 * N)
                 for k in ("harmful", "rejected", "harmless")}
        by_step[s] = share
        for k in tot:
            tot[k] += share[k] * ROUNDS[s] / total_rounds
    return Count(c_out=N * tot["harmful"], c_rej=N * tot["rejected"], by_step=by_step, table=table)
