"""The estimator's rotated surface-code patch and QEC round, as Stim instructions.

Stabilizers and the four CNOT layers come from the estimator (`qec.stabilizers`, `qec.round_schedule`),
so the simulated round is the estimator's round. One visit of a patch (decision 68):

    wait                data qubits: Z error (t_wait + t_load + fixed visit time) / T2
    reset helpers       wrong state with probability p_reset
    H on X-helpers      depolarizing p_1q
    4 CNOT layers       depolarizing p_2q on each pair; every qubit: Z error t_layer / T2
    H on X-helpers      depolarizing p_1q
    measure helpers     flipped with probability p_meas

"Helpers" are the d² − 1 check qubits (ancillas). The fixed visit time (cooling, basis changes, readout,
reset) is charged to the data qubits once per round together with the wait.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import stim

from ion_estimator import qec

from .noise import Noise


@dataclass(frozen=True)
class Patch:
    """Qubit indices of one distance-d patch, starting at `offset`."""

    d: int
    offset: int = 0
    name: str = "A"
    stabs: tuple = field(init=False)
    layers: tuple = field(init=False)       # 4 layers of (control, target) qubit pairs

    def __post_init__(self):
        stabs = tuple(qec.stabilizers(self.d))
        layers = []
        for layer in qec.round_schedule(self.d):
            pairs = []
            for s_idx, q in layer:
                a, dq = self.ancilla(s_idx), self.data(*q)
                pairs.append((a, dq) if stabs[s_idx].kind == "X" else (dq, a))
            layers.append(tuple(pairs))
        object.__setattr__(self, "stabs", stabs)
        object.__setattr__(self, "layers", tuple(layers))

    @property
    def n_qubits(self) -> int:
        return qec.ions_per_patch(self.d)

    def data(self, i: int, j: int) -> int:
        return self.offset + i * self.d + j

    def ancilla(self, s_idx: int) -> int:
        return self.offset + self.d * self.d + s_idx

    @property
    def data_qubits(self) -> list[int]:
        return [self.offset + k for k in range(self.d * self.d)]

    @property
    def ancillas(self) -> list[int]:
        return [self.ancilla(s) for s in range(len(self.stabs))]

    def ancillas_of(self, kind: str) -> list[int]:
        return [self.ancilla(s) for s, st in enumerate(self.stabs) if st.kind == kind]

    def support(self, s_idx: int) -> list[int]:
        return [self.data(*q) for q in self.stabs[s_idx].data if q is not None]

    def logical(self, basis: str) -> list[int]:
        """Data qubits of the logical operator. Z strings end on the left and right boundaries (where
        the Z-type weight-2 checks sit), so logical Z is a row; logical X is a column."""
        return [self.data(0, j) for j in range(self.d)] if basis == "Z" else [self.data(i, 0) for i in range(self.d)]

    def coords(self, x0: float = 0.0) -> list[tuple[int, tuple[float, float]]]:
        out = [(self.data(i, j), (x0 + 2 * j + 1, 2 * i + 1)) for i in range(self.d) for j in range(self.d)]
        out += [(self.ancilla(s), (x0 + 2 * st.plaquette[1], 2 * st.plaquette[0])) for s, st in enumerate(self.stabs)]
        return out


HERALD_X = -1.0      # first detector coordinate of a herald detector: (−1, qubit, herald number)


def is_herald(coords) -> bool:
    """Is a detector with these coordinates an erasure herald (Builder.erase)?"""
    return len(coords) >= 1 and coords[0] == HERALD_X


class Builder:
    """A Stim circuit under construction, remembering where each measurement sits in the record."""

    def __init__(self, noise: Noise):
        self.noise = noise
        self.c = stim.Circuit()
        self.n_meas = 0
        self.n_heralds = 0
        self.last: dict = {}                # key -> absolute index of its latest measurement

    def erase(self, qubits) -> None:
        """Heralded erasure (v1.7, decision 72): each qubit erased with probability p_erase. Each herald is
        a measurement record and gets its own detector at coordinates (−1, qubit, herald number), so a
        decoder sees which qubit was erased. Nothing is added when p_erase is 0."""
        p = getattr(self.noise, "p_erase", 0.0)
        qubits = list(qubits)
        if p <= 0 or not qubits:
            return
        self.c.append("HERALDED_ERASE", qubits, p)
        m = len(qubits)
        self.n_meas += m
        for i, q in enumerate(qubits):
            self.c.append("DETECTOR", [stim.target_rec(i - m)], [HERALD_X, q, self.n_heralds])
            self.n_heralds += 1

    def op(self, name: str, targets, arg: float | None = None) -> None:
        targets = list(targets)
        if not targets:
            return
        if arg is None:
            self.c.append(name, targets)
        elif arg > 0:
            self.c.append(name, targets, arg)

    def measure(self, qubits, keys, basis: str = "Z") -> None:
        """Measure with the result flipped with probability p_meas."""
        qubits = list(qubits)
        self.op("X_ERROR" if basis == "Z" else "Z_ERROR", qubits, self.noise.p_meas)
        self.c.append("M" if basis == "Z" else "MX", qubits)
        for k in keys:
            self.last[k] = self.n_meas
            self.n_meas += 1

    def rec(self, key) -> stim.GateTarget:
        return stim.target_rec(self.last[key] - self.n_meas)

    def reset(self, qubits, basis: str = "Z") -> None:
        qubits = list(qubits)
        self.c.append("R" if basis == "Z" else "RX", qubits)
        self.op("X_ERROR" if basis == "Z" else "Z_ERROR", qubits, self.noise.p_reset)

    def detector(self, keys, coords=()) -> None:
        self.c.append("DETECTOR", [self.rec(k) for k in keys], list(coords))

    def observable(self, keys, index: int = 0) -> None:
        self.c.append("OBSERVABLE_INCLUDE", [self.rec(k) for k in keys], index)

    # ---- the round ------------------------------------------------------------------

    def wait(self, patches, t: float) -> None:
        """Data qubits wait a time t (helpers are reset at the start of the round, so their wait is void).
        With erasures, each data qubit is erased with probability p_erase once per wait (decision 72)."""
        data = [q for p in patches for q in p.data_qubits]
        self.op("Z_ERROR", data, self.noise.idle(t))
        self.erase(data)

    def round_gates(self, patches) -> None:
        """Reset the helpers, run the four CNOT layers between the basis changes. No measurement."""
        nz = self.noise
        anc = [q for p in patches for q in p.ancillas]
        x_anc = [q for p in patches for q in p.ancillas_of("X")]
        everything = [q for p in patches for q in p.data_qubits + p.ancillas]
        self.reset(anc)
        self.op("H", x_anc)
        self.op("DEPOLARIZE1", x_anc, nz.p_1q)
        self.c.append("TICK")
        for step in range(4):
            pairs = [q for p in patches for pair in p.layers[step] for q in pair]
            self.op("CX", pairs)
            self.op("DEPOLARIZE2", pairs, nz.p_2q)
            self.erase(pairs)
            self.op("Z_ERROR", everything, nz.idle(nz.t_layer))
            self.c.append("TICK")
        self.op("H", x_anc)
        self.op("DEPOLARIZE1", x_anc, nz.p_1q)

    def measure_helpers(self, patches, r) -> None:
        """Measure every helper; the key of a result is (patch name, stabilizer index, r)."""
        qs = [q for p in patches for q in p.ancillas]
        keys = [(p.name, s, r) for p in patches for s in range(len(p.stabs))]
        self.measure(qs, keys)
