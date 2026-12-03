"""Input circuits: a flat gate list on logical qubits.

Gate names are lower-case. Supported:
    h, x, y, z, s, sdg, t, tdg, cx (cnot), cz, swap, ccx (toffoli), ccz,
    rz, rx, ry, p (u1), cp (cu1), crz,
    measure (Z basis), measure_x, reset, barrier, id
Rotation angles are in radians.

Circuits come from the built-in library (``library.py``), Qiskit (``qiskit_adapter.py``), QIR text
(``qir.py``), or the JSON format below:

    {"name": "bell", "n_qubits": 2,
     "gates": [["h", [0]], ["cx", [0, 1]], ["rz", [1], [0.3]], ["measure", [0]]]}
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

SUPPORTED = {
    "h", "x", "y", "z", "s", "sdg", "t", "tdg", "cx", "cz", "swap", "ccx", "ccz",
    "rz", "rx", "ry", "p", "cp", "crz", "measure", "measure_x", "reset", "barrier", "id",
}

ALIASES = {
    "cnot": "cx", "toffoli": "ccx", "u1": "p", "cu1": "cp", "phase": "p", "cphase": "cp",
    "measure_z": "measure", "mz": "measure", "i": "id", "s_adj": "sdg", "t_adj": "tdg",
    "s__adj": "sdg", "t__adj": "tdg", "sdag": "sdg", "tdag": "tdg",
}

ARITY = {
    "h": 1, "x": 1, "y": 1, "z": 1, "s": 1, "sdg": 1, "t": 1, "tdg": 1, "rz": 1, "rx": 1,
    "ry": 1, "p": 1, "measure": 1, "measure_x": 1, "reset": 1, "id": 1,
    "cx": 2, "cz": 2, "swap": 2, "cp": 2, "crz": 2, "ccx": 3, "ccz": 3,
}

N_PARAMS = {"rz": 1, "rx": 1, "ry": 1, "p": 1, "cp": 1, "crz": 1}


@dataclass(frozen=True)
class Gate:
    name: str
    qubits: tuple[int, ...]
    params: tuple[float, ...] = ()

    def __post_init__(self) -> None:
        name = ALIASES.get(self.name, self.name)
        object.__setattr__(self, "name", name)
        if name not in SUPPORTED:
            raise ValueError(f"unsupported gate {self.name!r}")
        if name != "barrier" and len(self.qubits) != ARITY[name]:
            raise ValueError(f"{name} acts on {ARITY[name]} qubit(s), got {self.qubits}")
        if len(self.params) != N_PARAMS.get(name, 0):
            raise ValueError(f"{name} takes {N_PARAMS.get(name, 0)} parameter(s)")
        if len(set(self.qubits)) != len(self.qubits):
            raise ValueError(f"{name} repeats a qubit: {self.qubits}")


@dataclass
class Circuit:
    name: str
    n_qubits: int
    gates: list[Gate] = field(default_factory=list)

    def add(self, name: str, *qubits: int, params: tuple[float, ...] = ()) -> "Circuit":
        g = Gate(name, tuple(qubits), tuple(params))
        for q in g.qubits:
            if not 0 <= q < self.n_qubits:
                raise ValueError(f"qubit {q} out of range for {self.n_qubits} qubits")
        self.gates.append(g)
        return self

    def append(self, other: "Circuit", qubit_map: list[int] | None = None) -> "Circuit":
        qubit_map = qubit_map or list(range(other.n_qubits))
        for g in other.gates:
            self.add(g.name, *(qubit_map[q] for q in g.qubits), params=g.params)
        return self

    # ---- OpenQASM 2 ------------------------------------------------------------------------

    def to_qasm(self) -> str:
        """OpenQASM 2.0 text (qelib1 gate names). Readable by Qiskit and most other tools."""
        names = {"p": "u1", "cp": "cu1"}
        lines = ["OPENQASM 2.0;", 'include "qelib1.inc";', f"qreg q[{self.n_qubits}];"]
        if any(g.name in ("measure", "measure_x") for g in self.gates):
            lines.append(f"creg c[{self.n_qubits}];")
        q = lambda i: f"q[{i}]"
        for g in self.gates:
            if g.name == "barrier":
                continue
            if g.name == "measure":
                lines.append(f"measure {q(g.qubits[0])} -> c[{g.qubits[0]}];")
            elif g.name == "measure_x":                 # X-basis measurement = H then Z measurement
                lines.append(f"h {q(g.qubits[0])};")
                lines.append(f"measure {q(g.qubits[0])} -> c[{g.qubits[0]}];")
            elif g.name == "ccz":                       # not in qelib1: H·CCX·H on the target
                a, b, t = g.qubits
                lines += [f"h {q(t)};", f"ccx {q(a)},{q(b)},{q(t)};", f"h {q(t)};"]
            else:
                par = f"({','.join(repr(float(x)) for x in g.params)})" if g.params else ""
                lines.append(f"{names.get(g.name, g.name)}{par} {','.join(q(i) for i in g.qubits)};")
        return "\n".join(lines) + "\n"

    # ---- JSON ----------------------------------------------------------------------------

    def to_json(self) -> dict:
        return {
            "name": self.name,
            "n_qubits": self.n_qubits,
            "gates": [[g.name, list(g.qubits)] + ([list(g.params)] if g.params else [])
                      for g in self.gates],
        }

    @classmethod
    def from_json(cls, data: dict) -> "Circuit":
        c = cls(str(data.get("name", "circuit")), int(data["n_qubits"]))
        for entry in data["gates"]:
            name, qubits = entry[0], entry[1]
            params = tuple(float(x) for x in entry[2]) if len(entry) > 2 else ()
            c.add(name, *qubits, params=params)
        return c


def load_circuit(spec: str, **kwargs) -> Circuit:
    """Load a circuit from a spec:

    - ``builtin:<name>`` (keyword arguments go to the builder), e.g. ``builtin:toffoli``
    - a ``.json`` file in the format above
    - a ``.qasm`` file (OpenQASM 2 or 3, read through Qiskit)
    - a ``.ll`` file (QIR base profile, text form)
    """
    if spec.startswith("builtin:"):
        from .library import build
        return build(spec.split(":", 1)[1], **kwargs)
    path = Path(spec)
    suffix = path.suffix.lower()
    if suffix == ".json":
        with open(path, encoding="utf-8") as fh:
            return Circuit.from_json(json.load(fh))
    if suffix == ".qasm":
        from .qiskit_adapter import from_qasm_file
        return from_qasm_file(path)
    if suffix == ".ll":
        from .qir import from_qir_file
        return from_qir_file(path)
    raise ValueError(f"cannot load circuit {spec!r}: use builtin:<name>, .json, .qasm or .ll")
