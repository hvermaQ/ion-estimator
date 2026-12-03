"""L1: circuit.py, lowering.py, library.py and the circuit readers (QASM, QIR, Qiskit)."""

import math
import pytest
from ion_estimator.circuit import Circuit
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.qir import from_qir_text
from ion_estimator.synthesis import t_per_rotation

QIR_TYPED = """
define void @main() #0 {
entry:
  call void @__quantum__qis__h__body(%Qubit* null)
  call void @__quantum__qis__cnot__body(%Qubit* null, %Qubit* inttoptr (i64 1 to %Qubit*))
  call void @__quantum__qis__t__adj(%Qubit* inttoptr (i64 1 to %Qubit*))
  call void @__quantum__qis__rz__body(double 0.25, %Qubit* null)
  call void @__quantum__qis__mz__body(%Qubit* null, %Result* null)
  ret void
}
attributes #0 = { "entry_point" "required_num_qubits"="2" "required_num_results"="1" }
"""

QIR_OPAQUE = """
  call void @__quantum__qis__h__body(ptr null)
  call void @__quantum__qis__cx__body(ptr null, ptr inttoptr (i64 2 to ptr))
  call void @__quantum__qis__mz__body(ptr inttoptr (i64 2 to ptr), ptr null)
"""

QISKIT_BUILTINS = {"qk_cdkm_adder", "qk_vbe_adder", "qk_draper_adder", "qk_rgqft_multiplier",
                   "qk_hrs_multiplier", "qk_quantum_volume", "qk_iqp", "qk_hidden_linear_function"}


def test_toffoli_counts():
    lc = lower(build("toffoli"), 1e-3, "ross_selinger")
    c = lc.counts
    assert (c["T"], c["CNOT"], c["H"]) == (7, 6, 2)
    assert c["INIT"] == 3 and c["MEAS_Z"] == 3


def test_paulis_go_to_frame_and_swap_is_free():
    circ = Circuit("c", 2).add("x", 0).add("z", 1).add("swap", 0, 1).add("h", 0)
    lc = lower(circ, 1e-3, "ross_selinger")
    assert lc.counts["pauli_frame"] == 2
    assert lc.counts["swap_relabel"] == 1
    # after the swap, logical qubit 0 lives on patch 1
    h = [op for op in lc.ops if op.kind == "H"][0]
    assert h.patches == (1,)


def test_cz_is_h_cnot_h():
    lc = lower(Circuit("c", 2).add("cz", 0, 1), 1e-3, "ross_selinger", measure_all_at_end=False)
    kinds = [op.kind for op in lc.ops if op.kind != "INIT"]
    assert kinds == ["H", "CNOT", "H"]


def test_exact_and_synthesised_rotations():
    circ = Circuit("c", 1).add("rz", 0, params=(math.pi / 4,)).add("rz", 0, params=(0.3,))
    eps = 1e-3
    lc = lower(circ, eps, "ross_selinger", measure_all_at_end=False)
    n_t = t_per_rotation("ross_selinger", eps, 1)
    assert lc.n_rotations == 1 and lc.t_per_rotation == n_t
    assert lc.counts["T"] == 1 + n_t
    assert lc.counts["H"] == n_t - 1


def test_dependencies_follow_each_patch():
    lc = lower(build("toffoli"), 1e-3, "ross_selinger")
    last = {}
    for op in lc.ops:
        expected = tuple(sorted({last[p] for p in op.patches if p in last}))
        assert op.deps == expected
        for p in op.patches:
            last[p] = op.id


def test_json_roundtrip():
    c = build("qft", n=3)
    assert Circuit.from_json(c.to_json()).gates == c.gates


def test_qir_typed_pointers():
    c = from_qir_text(QIR_TYPED)
    assert c.n_qubits == 2
    assert [(g.name, g.qubits) for g in c.gates] == [
        ("h", (0,)), ("cx", (0, 1)), ("tdg", (1,)), ("rz", (0,)), ("measure", (0,))]
    assert c.gates[3].params == (0.25,)


def test_qir_opaque_pointers():
    c = from_qir_text(QIR_OPAQUE)
    assert c.n_qubits == 3
    assert [(g.name, g.qubits) for g in c.gates] == [("h", (0,)), ("cx", (0, 2)), ("measure", (2,))]


def test_qiskit_adapter():
    qiskit = pytest.importorskip("qiskit")
    from ion_estimator.qiskit_adapter import from_qiskit

    qc = qiskit.QuantumCircuit(3)
    qc.h(0)
    qc.ccx(0, 1, 2)
    qc.cp(math.pi / 8, 0, 1)
    qc.measure_all()
    c = from_qiskit(qc)
    names = [g.name for g in c.gates]
    assert names[:3] == ["h", "ccx", "cp"]
    assert names.count("measure") == 3


def test_qiskit_transpiles_unknown_gates():
    qiskit = pytest.importorskip("qiskit")
    from ion_estimator.qiskit_adapter import from_qiskit

    qc = qiskit.QuantumCircuit(2)
    qc.sx(0)            # not in our gate set: rewritten by transpile at optimization level 0
    qc.cx(0, 1)
    c = from_qiskit(qc)
    assert all(g.name in {"h", "s", "sdg", "rz", "rx", "ry", "p", "cx", "x", "z", "y"} for g in c.gates)


@pytest.mark.parametrize("name", sorted(__import__("ion_estimator.library", fromlist=["x"]).CATALOGUE))
def test_every_builtin_builds_and_lowers(name):
    if name in QISKIT_BUILTINS:
        pytest.importorskip("qiskit")
    lc = lower(build(name), 1e-3, "ross_selinger")
    assert lc.ops and lc.counts["INIT"] >= 1


def test_mcx_t_count_formula():
    for n in (2, 3, 4, 5):
        assert lower(build("mcx", n_controls=n), 1e-3, "ross_selinger").counts["T"] == 7 * (2 * n - 3)


def test_qft_adder_rotation_count():
    # n(n+1)/2 controlled phases from a into b plus two QFTs of n(n-1)/2 each; angles pi/2^k
    n = 3
    circ = build("qft_adder", n=n)
    assert sum(g.name == "cp" for g in circ.gates) == n * (n + 1) // 2 + n * (n - 1)


def test_probes_isolate_bottlenecks():
    # parallel_t has no H after any T (no decoder waits); t_ladder has one after every T but the last
    assert lower(build("parallel_t", n=3, layers=2), 1e-3, "ross_selinger").counts["H"] == 0
    assert lower(build("t_ladder", n_t=5), 1e-3, "ross_selinger").counts["H"] == 4


@pytest.mark.parametrize("name", ["toffoli", "ccz", "mcz", "qft", "qft_adder", "qpe", "grover",
                                  "ising_trotter", "hea", "random_clifford_t", "bernstein_vazirani"])
def test_qasm_export_round_trip(tmp_path, name):
    """Export to OpenQASM 2, read back through Qiskit: the estimator must see the same operations."""
    pytest.importorskip("qiskit")
    from ion_estimator.qiskit_adapter import from_qasm_file

    circ = build(name)
    path = tmp_path / f"{name}.qasm"
    path.write_text(circ.to_qasm())
    back = from_qasm_file(path)
    kinds = ("INIT", "CNOT", "H", "S", "T", "MEAS_Z", "MEAS_X")
    a = lower(circ, 1e-3, "ross_selinger").counts
    b = lower(back, 1e-3, "ross_selinger").counts
    assert {k: a[k] for k in kinds} == {k: b[k] for k in kinds}
