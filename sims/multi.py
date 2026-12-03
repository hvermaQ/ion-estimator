"""Several patches, transversal CNOTs between them, and the bookkeeping of which checks compare with which.

A transversal CNOT from patch c (control) to patch t (target) changes what the next round's checks
mean: the X check s of c now reads what X check s of c times X check s of t read before, and the
Z check s of t reads what Z check s of t times Z check s of c read before. `Sim` keeps, for every
patch and kind of check, the set of patches whose previous results the next result must be compared
with, through any sequence of CNOTs, and writes the detectors accordingly.

Detector coordinates are (x, y, round, patch index, kind) with kind 0 = Z check, 1 = X check; the
ordered decoder reads them (decoders.py). For that decoder the patches must be added in an order in
which every CNOT goes from an earlier patch to a later one.
"""

from __future__ import annotations

import stim

from .noise import Noise
from .surface import Builder, Patch


class Sim:
    def __init__(self, d: int, noise: Noise, t_wait: float = 0.0, t_load: float = 0.0):
        self.d, self.noise = d, noise
        self.b = Builder(noise)
        self.t_between = t_wait + t_load + noise.t_visit_fixed
        self.patches: dict[str, Patch] = {}
        self.index: dict[str, int] = {}
        self.prepared: dict[str, str] = {}             # patch -> basis it was prepared in
        self.seen: set[str] = set()                    # patches that have had a round
        self.refs: dict[tuple[str, str], set[str]] = {}
        self.round_no = 0
        self.n_obs = 0

    @property
    def circuit(self) -> stim.Circuit:
        return self.b.c

    def _x0(self, name: str) -> float:
        return self.index[name] * (2 * self.d + 4.0)

    def add_patch(self, name: str, basis: str = "Z") -> Patch:
        """A new patch with its data qubits prepared in |0> (basis Z) or |+> (basis X)."""
        if basis not in ("Z", "X"):
            raise ValueError("basis must be Z or X")
        offset = sum(p.n_qubits for p in self.patches.values())
        p = Patch(self.d, offset, name)
        self.patches[name], self.index[name], self.prepared[name] = p, len(self.index), basis
        for q, xy in p.coords(self._x0(name)):
            self.b.c.append("QUBIT_COORDS", [q], list(xy))
        self.b.reset(p.data_qubits, basis)
        for kind in "ZX":
            self.refs[name, kind] = {name}
        return p

    def cnot(self, control: str, target: str) -> None:
        """Transversal CNOT: one more two-qubit layer for both patches."""
        if self.index[control] >= self.index[target]:
            raise ValueError("add the patches so that every CNOT goes from an earlier patch to a later one")
        c, t = self.patches[control], self.patches[target]
        pairs = [q for qc, qt in zip(c.data_qubits, t.data_qubits) for q in (qc, qt)]
        self.b.op("CX", pairs)
        self.b.op("DEPOLARIZE2", pairs, self.noise.p_2q)
        self.b.op("Z_ERROR", c.data_qubits + t.data_qubits, self.noise.idle(self.noise.t_layer))
        self.b.c.append("TICK")
        self.refs[control, "X"] ^= self.refs[target, "X"]
        self.refs[target, "Z"] ^= self.refs[control, "Z"]

    def wait(self, names) -> None:
        self.b.wait([self.patches[n] for n in names], self.t_between)

    def round(self, names, wait: bool = True) -> None:
        """One visit of the named patches: the wait, the round, and the detectors."""
        ps = [self.patches[n] for n in names]
        if wait:
            self.b.wait(ps, self.t_between)
        before = dict(self.b.last)                      # results as they stood before this round
        self.b.round_gates(ps)
        r = self.round_no
        self.b.measure_helpers(ps, r)
        for p in ps:
            first = p.name not in self.seen
            for s, st in enumerate(p.stabs):
                refs = self.refs[p.name, st.kind]
                if first and (st.kind != self.prepared[p.name] or refs != {p.name}):
                    continue                            # not fixed by the preparation
                keys = [(p.name, s, r)]
                if not first or refs != {p.name}:
                    keys += [k for q in sorted(refs) for k in [self._last(before, q, s)] if not (first and q == p.name)]
                self._detector(keys, p, st, r)
            self.seen.add(p.name)
            for kind in "ZX":
                self.refs[p.name, kind] = {p.name}
        self.b.c.append("TICK")
        self.round_no += 1

    @staticmethod
    def _last(before: dict, patch: str, s: int):
        keys = [k for k in before if k[0] == patch and k[1] == s]
        if not keys:
            raise ValueError(f"patch {patch} has no earlier round to compare with")
        return max(keys, key=lambda k: before[k])

    def _detector(self, keys, p: Patch, st, r: int) -> None:
        self.b.detector(keys, (self._x0(p.name) + 2 * st.plaquette[1], 2 * st.plaquette[0], r,
                               self.index[p.name], 0 if st.kind == "Z" else 1))

    def measure_out(self, name: str, basis: str, observable: bool = True) -> int | None:
        """Read out every data qubit of a patch. Its checks of that kind follow from the results and are
        compared with the last round; the logical value becomes an observable. Returns its index."""
        p = self.patches[name]
        self.b.measure(p.data_qubits, [("data", q) for q in p.data_qubits], basis)
        for s, st in enumerate(p.stabs):
            if st.kind == basis:
                keys = [("data", q) for q in p.support(s)]
                keys += [self._last(self.b.last, q, s) for q in sorted(self.refs[name, basis])]
                self._detector(keys, p, st, self.round_no)
        if not observable:
            return None
        self.b.observable([("data", q) for q in p.logical(basis)], self.n_obs)
        self.n_obs += 1
        return self.n_obs - 1
