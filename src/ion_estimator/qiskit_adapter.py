"""Circuits from Qiskit: a ``QuantumCircuit`` object or an OpenQASM file.

Gates outside our supported set are first rewritten into it with ``qiskit.transpile`` at
optimization level 0, so Qiskit decomposes but does not optimize (v1 runs circuits as written).
Qiskit is imported lazily; the rest of the package does not need it.
"""

from __future__ import annotations

from pathlib import Path

from .circuit import ALIASES, SUPPORTED, Circuit

# Gate names in Qiskit that map directly onto ours.
_QISKIT_NAMES = {
    "h": "h", "x": "x", "y": "y", "z": "z", "s": "s", "sdg": "sdg", "t": "t", "tdg": "tdg",
    "cx": "cx", "cz": "cz", "swap": "swap", "ccx": "ccx", "ccz": "ccz",
    "rz": "rz", "rx": "rx", "ry": "ry", "p": "p", "u1": "p", "cp": "cp", "cu1": "cp",
    "crz": "crz", "measure": "measure", "reset": "reset", "barrier": "barrier", "id": "id",
}

_BASIS = ["h", "x", "y", "z", "s", "sdg", "t", "tdg", "cx", "cz", "swap", "ccx",
          "rz", "rx", "ry", "p", "cp", "crz", "measure", "reset", "id"]


def _import_qiskit():
    try:
        import qiskit  # noqa: F401
        from qiskit import transpile
    except ImportError as exc:  # pragma: no cover - depends on environment
        raise ImportError("Qiskit is needed for this input: pip install qiskit") from exc
    return transpile


def from_qiskit(qc, name: str | None = None) -> Circuit:
    """Convert a Qiskit ``QuantumCircuit``."""
    transpile = _import_qiskit()
    names = {inst.operation.name for inst in qc.data}
    if not names <= set(_QISKIT_NAMES):
        qc = transpile(qc, basis_gates=_BASIS, optimization_level=0)
    out = Circuit(name or qc.name or "qiskit_circuit", qc.num_qubits)
    for inst in qc.data:
        op = inst.operation
        gname = _QISKIT_NAMES.get(op.name)
        if gname is None:
            raise ValueError(f"gate {op.name!r} could not be mapped after transpiling")
        if gname == "barrier":
            continue
        qubits = tuple(qc.find_bit(q).index for q in inst.qubits)
        params = tuple(float(p) for p in op.params) if gname in ("rz", "rx", "ry", "p", "cp", "crz") else ()
        out.add(ALIASES.get(gname, gname), *qubits, params=params)
    assert all(g.name in SUPPORTED for g in out.gates)
    return out


def from_qasm_file(path: str | Path) -> Circuit:
    """Read an OpenQASM 2 or 3 file through Qiskit."""
    _import_qiskit()
    from qiskit import qasm2

    text = Path(path).read_text(encoding="utf-8")
    if text.lstrip().startswith("OPENQASM 3"):
        from qiskit import qasm3
        qc = qasm3.loads(text)
    else:
        qc = qasm2.loads(text, custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)
    return from_qiskit(qc, name=Path(path).stem)
