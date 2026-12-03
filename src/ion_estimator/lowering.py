"""Lowering: input circuit → logical operations the machine executes (docs/logical_operations.md).

Result: a list of operations of kind INIT, CNOT, H, S, T, MEAS_Z, MEAS_X on patches, in a valid
execution order, each with its dependencies (the previous operation on each of its patches).

- Paulis go into the Pauli frame: counted, never executed.
- Cliffords are kept as gates (they are not pushed to the end, which would create multi-qubit
  Pauli rotations that need many patches in the zone at once). No circuit optimization in v1.
- SWAP is a relabel of which patch holds which logical qubit: free, because patches are physically
  movable and only the bookkeeping changes.
- T† costs the same as T (same magic state, correction S† instead of S); S† costs the same as S.
- CZ = H·CNOT·H on the target. Rotations at multiples of π/4 are exact Clifford+T; other angles are
  synthesised (``synthesis.py``).
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field

from .circuit import Circuit
from .synthesis import exact_eighths, proxy_sequence, t_per_rotation

KINDS = ("INIT", "CNOT", "H", "S", "T", "MEAS_Z", "MEAS_X")


@dataclass(frozen=True)
class LogicalOp:
    id: int
    kind: str
    patches: tuple[int, ...]       # CNOT: (control, target)
    deps: tuple[int, ...]
    origin: str                    # input gate it came from


@dataclass
class LoweredCircuit:
    name: str
    n_patches: int
    ops: list[LogicalOp]
    counts: Counter = field(default_factory=Counter)   # logical ops by kind + bookkeeping counts
    n_rotations: int = 0                               # rotations needing synthesis
    t_per_rotation: int = 0

    @property
    def n_T(self) -> int:
        return self.counts["T"]

    def ops_on(self, patch: int) -> list[LogicalOp]:
        return [op for op in self.ops if patch in op.patches]


def count_synthesised_rotations(circ: Circuit) -> int:
    """Rotations whose angle is not a multiple of π/4 (these need synthesis)."""
    n = 0
    for g in circ.gates:
        if g.name in ("rz", "rx", "ry", "p"):
            n += exact_eighths(g.params[0]) is None
        elif g.name == "cp":
            th = g.params[0]
            n += sum(exact_eighths(a) is None for a in (th / 2, -th / 2, th / 2))
        elif g.name == "crz":
            th = g.params[0]
            n += sum(exact_eighths(a) is None for a in (th / 2, -th / 2))
    return n


class _Builder:
    def __init__(self, circ: Circuit, n_t_rot: int, measure_all_at_end: bool) -> None:
        self.circ = circ
        self.n_t_rot = n_t_rot
        self.measure_all_at_end = measure_all_at_end
        self.ops: list[LogicalOp] = []
        self.counts: Counter = Counter()
        self.label_to_patch = list(range(circ.n_qubits))   # logical label -> patch (SWAP relabels)
        self.last: dict[int, int] = {}                     # patch -> id of last op on it
        self.live: set[int] = set()                        # initialized and not measured

    def _emit(self, kind: str, patches: tuple[int, ...], origin: str) -> None:
        for p in patches:
            if p not in self.live and kind != "INIT":
                self._emit("INIT", (p,), "init")
        deps = tuple(sorted({self.last[p] for p in patches if p in self.last}))
        op = LogicalOp(len(self.ops), kind, patches, deps, origin)
        self.ops.append(op)
        for p in patches:
            self.last[p] = op.id
        if kind == "INIT":
            self.live.add(patches[0])
        elif kind in ("MEAS_Z", "MEAS_X"):
            self.live.discard(patches[0])
        self.counts[kind] += 1

    def _p(self, q: int) -> int:
        return self.label_to_patch[q]

    def _rz(self, theta: float, q: int, origin: str) -> None:
        k = exact_eighths(theta)
        p = self._p(q)
        if k is None:
            self.counts["rotations_synthesised"] += 1
            for g in proxy_sequence(self.n_t_rot):
                self._emit("T" if g == "t" else "H", (p,), origin)
            return
        self.counts["rotations_exact"] += 1
        # Rz(kπ/4) = T^k up to phase; T^2 = S, T^4 = Z (frame).
        if k & 4:
            self.counts["pauli_frame"] += 1
        if k & 2:
            self._emit("S", (p,), origin)
        if k & 1:
            self._emit("T", (p,), origin)

    def _toffoli(self, a: int, b: int, t: int, origin: str) -> None:
        P = self._p
        seq = [("h", t), ("cx", b, t), ("t", t), ("cx", a, t), ("t", t), ("cx", b, t), ("t", t),
               ("cx", a, t), ("t", b), ("t", t), ("h", t), ("cx", a, b), ("t", a), ("t", b),
               ("cx", a, b)]
        for item in seq:
            if item[0] == "h":
                self._emit("H", (P(item[1]),), origin)
            elif item[0] == "t":
                self._emit("T", (P(item[1]),), origin)
            else:
                self._emit("CNOT", (P(item[1]), P(item[2])), origin)

    def run(self) -> None:
        for g in self.circ.gates:
            n, q = g.name, g.qubits
            if n in ("barrier", "id"):
                continue
            if n in ("x", "y", "z"):
                self.counts["pauli_frame"] += 1
            elif n == "h":
                self._emit("H", (self._p(q[0]),), n)
            elif n in ("s", "sdg"):
                self._emit("S", (self._p(q[0]),), n)
            elif n in ("t", "tdg"):
                self._emit("T", (self._p(q[0]),), n)
            elif n == "cx":
                self._emit("CNOT", (self._p(q[0]), self._p(q[1])), n)
            elif n == "cz":
                t = self._p(q[1])
                self._emit("H", (t,), n)
                self._emit("CNOT", (self._p(q[0]), t), n)
                self._emit("H", (t,), n)
            elif n == "swap":
                a, b = q
                self.label_to_patch[a], self.label_to_patch[b] = (
                    self.label_to_patch[b], self.label_to_patch[a])
                self.counts["swap_relabel"] += 1
            elif n in ("rz", "p"):
                self._rz(g.params[0], q[0], n)
            elif n == "rx":
                p = self._p(q[0])
                self._emit("H", (p,), n)
                self._rz(g.params[0], q[0], n)
                self._emit("H", (p,), n)
            elif n == "ry":
                p = self._p(q[0])
                self._emit("S", (p,), n)      # S†
                self._emit("H", (p,), n)
                self._rz(g.params[0], q[0], n)
                self._emit("H", (p,), n)
                self._emit("S", (p,), n)
            elif n == "cp":
                th = g.params[0]
                c, t = q
                self._rz(th / 2, c, n)
                self._emit("CNOT", (self._p(c), self._p(t)), n)
                self._rz(-th / 2, t, n)
                self._emit("CNOT", (self._p(c), self._p(t)), n)
                self._rz(th / 2, t, n)
            elif n == "crz":
                th = g.params[0]
                c, t = q
                self._rz(th / 2, t, n)
                self._emit("CNOT", (self._p(c), self._p(t)), n)
                self._rz(-th / 2, t, n)
                self._emit("CNOT", (self._p(c), self._p(t)), n)
            elif n == "ccx":
                self.counts["toffoli_input"] += 1
                self._toffoli(q[0], q[1], q[2], n)
            elif n == "ccz":
                self.counts["toffoli_input"] += 1
                self._emit("H", (self._p(q[2]),), n)
                self._toffoli(q[0], q[1], q[2], n)
                self._emit("H", (self._p(q[2]),), n)
            elif n == "measure":
                self._emit("MEAS_Z", (self._p(q[0]),), n)
            elif n == "measure_x":
                self._emit("MEAS_X", (self._p(q[0]),), n)
            elif n == "reset":
                self._emit("INIT", (self._p(q[0]),), n)
            else:  # pragma: no cover - guarded by Gate validation
                raise ValueError(f"unhandled gate {n}")
        if self.measure_all_at_end:
            for p in sorted(self.live):
                self._emit("MEAS_Z", (p,), "final_measure")


def lower(circ: Circuit, eps_syn_total: float, synthesis_model: str,
          measure_all_at_end: bool = True) -> LoweredCircuit:
    n_rot = count_synthesised_rotations(circ)
    n_t_rot = t_per_rotation(synthesis_model, eps_syn_total, n_rot) if n_rot else 0
    b = _Builder(circ, n_t_rot, measure_all_at_end)
    b.run()
    return LoweredCircuit(circ.name, circ.n_qubits, b.ops, b.counts, n_rot, n_t_rot)
