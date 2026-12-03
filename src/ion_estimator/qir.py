"""Circuits from QIR (text form, ``.ll``), base profile.

Reads straight-line calls to ``__quantum__qis__*`` with statically addressed qubits, in either
typed-pointer form (``%Qubit* inttoptr (i64 1 to %Qubit*)``) or opaque-pointer form
(``ptr inttoptr (i64 1 to ptr)``); ``null`` is qubit 0. No dependency on pyqir.

Not supported: dynamic qubit allocation and classical control flow (adaptive profile).
"""

from __future__ import annotations

import re
from pathlib import Path

from .circuit import ARITY, Circuit

_CALL = re.compile(r"call\s+\w+\s+@__quantum__qis__(\w+?)__(body|adj|ctl)\s*\((.*)\)\s*(?:#\d+)?\s*$")
_INTTOPTR = re.compile(r"inttoptr\s*\(\s*i64\s+(\d+)\s+to")
_REQUIRED = re.compile(r'"required_num_qubits"\s*=\s*"(\d+)"')

_QIS = {
    "h": "h", "x": "x", "y": "y", "z": "z", "s": "s", "t": "t",
    "cnot": "cx", "cx": "cx", "cz": "cz", "swap": "swap", "ccx": "ccx",
    "rx": "rx", "ry": "ry", "rz": "rz",
    "mz": "measure", "m": "measure", "mresetz": "measure", "reset": "reset",
}
_ADJ = {"s": "sdg", "t": "tdg"}


def _split_args(text: str) -> list[str]:
    """Split call arguments at top-level commas (``inttoptr (...)`` contains parentheses)."""
    args, depth, cur = [], 0, []
    for ch in text:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            args.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    if cur:
        args.append("".join(cur).strip())
    return args


def _pointer_index(arg: str) -> int | None:
    if "null" in arg.split():
        return 0
    m = _INTTOPTR.search(arg)
    return int(m.group(1)) if m else None


def from_qir_text(text: str, name: str = "qir_circuit") -> Circuit:
    if "__quantum__rt__qubit_allocate" in text:
        raise ValueError("dynamic qubit allocation is not supported; use base-profile QIR")
    gates: list[tuple[str, tuple[int, ...], tuple[float, ...]]] = []
    max_q = -1
    for line in text.splitlines():
        line = line.strip()
        if not line.startswith("call"):
            continue
        m = _CALL.search(line)
        if not m:
            continue
        qis, variant, argtext = m.group(1), m.group(2), m.group(3)
        if variant == "ctl":
            raise ValueError(f"controlled variant of {qis} is not supported")
        gname = _ADJ.get(qis) if variant == "adj" else _QIS.get(qis)
        if gname is None:
            raise ValueError(f"unsupported QIR operation __quantum__qis__{qis}__{variant}")
        args = _split_args(argtext)
        params = tuple(float(a.split()[-1]) for a in args if a.startswith("double"))
        pointers = [a for a in args if not a.startswith("double")]
        arity = ARITY[gname]
        qubits = []
        for a in pointers[:arity]:          # for mz, the second pointer is the result
            idx = _pointer_index(a)
            if idx is None:
                raise ValueError(f"cannot read a static qubit from {a!r}")
            qubits.append(idx)
        max_q = max(max_q, *qubits)
        gates.append((gname, tuple(qubits), params))
    req = _REQUIRED.search(text)
    n = int(req.group(1)) if req else max_q + 1
    c = Circuit(name, max(n, max_q + 1))
    for gname, qubits, params in gates:
        c.add(gname, *qubits, params=params)
    return c


def from_qir_file(path: str | Path) -> Circuit:
    return from_qir_text(Path(path).read_text(encoding="utf-8"), name=Path(path).stem)
