"""Built-in circuits, so the estimator and its tests run without any circuit framework installed.

Gate-level constructions follow Quanti's circuit library (Nielsen & Chuang's Toffoli, the v-chain
multi-controlled X, Cuccaro's ripple-carry adder, the textbook QFT). Larger or different circuits
should come from Qiskit or QIR.
"""

from __future__ import annotations

import math
from typing import Callable

from .circuit import Circuit


def _toffoli_on(c: Circuit, a: int, b: int, t: int) -> None:
    """Clifford+T Toffoli (Nielsen & Chuang Fig. 4.9): 7 T/T†, 6 CNOT, 2 H."""
    c.add("h", t)
    c.add("cx", b, t); c.add("tdg", t)
    c.add("cx", a, t); c.add("t", t)
    c.add("cx", b, t); c.add("tdg", t)
    c.add("cx", a, t); c.add("t", b); c.add("t", t)
    c.add("h", t)
    c.add("cx", a, b); c.add("t", a); c.add("tdg", b)
    c.add("cx", a, b)


def toffoli() -> Circuit:
    """Controls 0 and 1, target 2."""
    c = Circuit("toffoli", 3)
    _toffoli_on(c, 0, 1, 2)
    return c


def ccz() -> Circuit:
    c = Circuit("ccz", 3)
    c.add("h", 2)
    _toffoli_on(c, 0, 1, 2)
    c.add("h", 2)
    return c


def ghz(n: int = 4) -> Circuit:
    """Clifford-only: H then a CNOT chain. Useful to see sweep cost without magic states."""
    c = Circuit(f"ghz{n}", n)
    c.add("h", 0)
    for i in range(n - 1):
        c.add("cx", i, i + 1)
    return c


def mcx(n_controls: int = 3) -> Circuit:
    """Multi-controlled X, v-chain with n−2 ancillas returned to |0⟩. T count 7·(2n−3)."""
    if n_controls < 2:
        raise ValueError("n_controls must be at least 2")
    if n_controls == 2:
        c = toffoli()
        c.name = "mcx2"
        return c
    n_anc = n_controls - 2
    c = Circuit(f"mcx{n_controls}", n_controls + 1 + n_anc)
    ctrl = list(range(n_controls))
    targ = n_controls
    anc = [n_controls + 1 + i for i in range(n_anc)]
    _toffoli_on(c, ctrl[0], ctrl[1], anc[0])
    for i in range(n_anc - 1):
        _toffoli_on(c, ctrl[i + 2], anc[i], anc[i + 1])
    _toffoli_on(c, ctrl[-1], anc[-1], targ)
    for i in reversed(range(n_anc - 1)):
        _toffoli_on(c, ctrl[i + 2], anc[i], anc[i + 1])
    _toffoli_on(c, ctrl[0], ctrl[1], anc[0])
    return c


def qft(n: int = 4, approx_degree: int | None = None, swaps: bool = True) -> Circuit:
    """Textbook QFT. Controlled phases CP(π/2^k); rotations beyond ``approx_degree`` are dropped."""
    c = Circuit(f"qft{n}", n)
    for j in range(n):
        c.add("h", j)
        for k in range(j + 1, n):
            dist = k - j
            if approx_degree is not None and dist > approx_degree:
                continue
            c.add("cp", k, j, params=(math.pi / 2 ** dist,))
    if swaps:
        for i in range(n // 2):
            c.add("swap", i, n - 1 - i)
    return c


def cuccaro_adder(n: int = 2) -> Circuit:
    """Ripple-carry adder: |a⟩|b⟩ → |a⟩|a+b⟩ with carry out. 2n Toffolis in a chain (T-serial).
    Layout: carry-in 0, then a[i], b[i] interleaved, then carry-out."""
    c = Circuit(f"cuccaro{n}", 2 * n + 2)
    c0 = 0
    a = [1 + 2 * i for i in range(n)]
    b = [2 + 2 * i for i in range(n)]
    z = 2 * n + 1

    def maj(x: int, y: int, w: int) -> None:
        c.add("cx", w, y)
        c.add("cx", w, x)
        _toffoli_on(c, x, y, w)

    def uma(x: int, y: int, w: int) -> None:
        _toffoli_on(c, x, y, w)
        c.add("cx", w, x)
        c.add("cx", x, y)

    maj(c0, b[0], a[0])
    for i in range(1, n):
        maj(a[i - 1], b[i], a[i])
    c.add("cx", a[n - 1], z)
    for i in reversed(range(1, n)):
        uma(a[i - 1], b[i], a[i])
    uma(c0, b[0], a[0])
    return c


# ---- more hand-built circuits --------------------------------------------------------------

def _mcx_on(c: Circuit, ctrls: list[int], target: int, anc: list[int]) -> None:
    """Multi-controlled X on arbitrary qubits, v-chain with len(ctrls) − 2 clean ancillas."""
    n = len(ctrls)
    if n == 1:
        c.add("cx", ctrls[0], target)
        return
    if n == 2:
        _toffoli_on(c, ctrls[0], ctrls[1], target)
        return
    if len(anc) < n - 2:
        raise ValueError("v-chain needs n_controls − 2 ancillas")
    _toffoli_on(c, ctrls[0], ctrls[1], anc[0])
    for i in range(n - 3):
        _toffoli_on(c, ctrls[i + 2], anc[i], anc[i + 1])
    _toffoli_on(c, ctrls[-1], anc[n - 3], target)
    for i in reversed(range(n - 3)):
        _toffoli_on(c, ctrls[i + 2], anc[i], anc[i + 1])
    _toffoli_on(c, ctrls[0], ctrls[1], anc[0])


def _mcz_on(c: Circuit, qubits: list[int], anc: list[int]) -> None:
    """Multi-controlled Z over ``qubits`` (symmetric): H·MCX·H on the last qubit."""
    if len(qubits) == 1:
        c.add("z", qubits[0])
        return
    if len(qubits) == 2:
        c.add("cz", qubits[0], qubits[1])
        return
    t = qubits[-1]
    c.add("h", t)
    _mcx_on(c, qubits[:-1], t, anc)
    c.add("h", t)


def mcz(n_controls: int = 3) -> Circuit:
    """Multi-controlled Z, v-chain. Layout: controls, target, then n−2 ancillas."""
    n_anc = max(0, n_controls - 2)
    c = Circuit(f"mcz{n_controls}", n_controls + 1 + n_anc)
    _mcz_on(c, list(range(n_controls + 1)), list(range(n_controls + 1, n_controls + 1 + n_anc)))
    return c


def _qft_on(c: Circuit, qubits: list[int], inverse: bool = False) -> None:
    """QFT without swaps on ``qubits`` (MSB first): qubit j ends holding phase 0.x_j…x_{n−1}."""
    n = len(qubits)
    ops: list[tuple] = []
    for j in range(n):
        ops.append(("h", j))
        for k in range(j + 1, n):
            ops.append(("cp", k, j, math.pi / 2 ** (k - j)))
    if inverse:
        ops = [(o[0], o[1], o[2], -o[3]) if o[0] == "cp" else o for o in reversed(ops)]
    for o in ops:
        if o[0] == "h":
            c.add("h", qubits[o[1]])
        else:
            c.add("cp", qubits[o[1]], qubits[o[2]], params=(o[3],))


def qft_adder(n: int = 3) -> Circuit:
    """Draper adder: |a⟩|b⟩ → |a⟩|a+b mod 2^n⟩. QFT on b, controlled phases from a, inverse QFT.
    Layout: a (MSB first) then b. Rotation-heavy: n(n+1)/2 controlled phases plus two QFTs."""
    c = Circuit(f"qft_adder{n}", 2 * n)
    a, b = list(range(n)), list(range(n, 2 * n))
    _qft_on(c, b)
    for j in range(n):
        for k in range(j, n):
            c.add("cp", a[k], b[j], params=(math.pi / 2 ** (k - j),))
    _qft_on(c, b, inverse=True)
    return c


def qpe(n_counting: int = 4, phase: float = 0.3125) -> Circuit:
    """Phase estimation of U = P(2π·phase) on one target prepared in |1⟩. Counting qubits 0..n−1
    (qubit 0 most significant), target n. Controlled powers are controlled phases."""
    c = Circuit(f"qpe{n_counting}", n_counting + 1)
    t = n_counting
    c.add("x", t)
    for q in range(n_counting):
        c.add("h", q)
    for q in range(n_counting):
        power = 2 ** (n_counting - 1 - q)
        theta = (2 * math.pi * phase * power) % (2 * math.pi)
        c.add("cp", q, t, params=(theta,))
    _qft_on(c, list(range(n_counting)), inverse=True)
    return c


def grover(n: int = 3, marked: int | None = None, iterations: int | None = None) -> Circuit:
    """Grover search on n qubits for one marked state; oracle and diffuser are multi-controlled Z
    gates (v-chain, n−2 ancillas). Default iterations ⌊π/4·√2^n⌋."""
    marked = (2 ** n - 1) if marked is None else marked
    iterations = iterations if iterations is not None else max(1, int(math.pi / 4 * math.sqrt(2 ** n)))
    n_anc = max(0, n - 2)
    c = Circuit(f"grover{n}", n + n_anc)
    data, anc = list(range(n)), list(range(n, n + n_anc))
    for q in data:
        c.add("h", q)
    zeros = [q for q in data if not (marked >> (n - 1 - q)) & 1]
    for _ in range(iterations):
        for q in zeros:
            c.add("x", q)
        _mcz_on(c, data, anc)
        for q in zeros:
            c.add("x", q)
        for q in data:
            c.add("h", q)
            c.add("x", q)
        _mcz_on(c, data, anc)
        for q in data:
            c.add("x", q)
            c.add("h", q)
    return c


def ising_trotter(n: int = 4, steps: int = 2, dt: float = 0.1, J: float = 1.0, h: float = 1.0) -> Circuit:
    """Transverse-field Ising chain, first-order Trotter: per step, exp(−iJ dt Z_iZ_{i+1}) on each bond
    (CNOT, Rz, CNOT) then exp(−ih dt X_i) on each site (Rx). Rotation-heavy, nearest-neighbour."""
    c = Circuit(f"ising{n}x{steps}", n)
    for _ in range(steps):
        for i in range(n - 1):
            c.add("cx", i, i + 1)
            c.add("rz", i + 1, params=(2 * J * dt,))
            c.add("cx", i, i + 1)
        for i in range(n):
            c.add("rx", i, params=(2 * h * dt,))
    return c


def hea(n: int = 4, layers: int = 2, seed: int = 1) -> Circuit:
    """Hardware-efficient ansatz: layers of Ry(θ) on every qubit and a CNOT ladder; random angles."""
    import random
    rng = random.Random(seed)
    c = Circuit(f"hea{n}x{layers}", n)
    for _ in range(layers):
        for q in range(n):
            c.add("ry", q, params=(rng.uniform(0.1, 3.0),))
        for q in range(n - 1):
            c.add("cx", q, q + 1)
    return c


def random_clifford_t(n: int = 5, depth: int = 20, t_fraction: float = 0.25, seed: int = 1) -> Circuit:
    """Unstructured baseline: random single-qubit gates (T with probability t_fraction, else H or S)
    and random CNOTs. Loosely coupled T gates give the scheduler real freedom."""
    import random
    rng = random.Random(seed)
    c = Circuit(f"rand_ct{n}x{depth}", n)
    for _ in range(depth):
        qs = list(range(n))
        rng.shuffle(qs)
        while len(qs) >= 2 and rng.random() < 0.5:
            a, b = qs.pop(), qs.pop()
            c.add("cx", a, b)
        for q in qs:
            r = rng.random()
            c.add("t" if r < t_fraction else ("h" if r < (1 + t_fraction) / 2 else "s"), q)
    return c


def t_ladder(n_t: int = 10) -> Circuit:
    """One qubit, T H T H …: every T is followed by a gate that does not commute with its pending S,
    so each waits for the decoder. Probes the reaction-limited regime."""
    c = Circuit(f"t_ladder{n_t}", 1)
    for i in range(n_t):
        c.add("t", 0)
        if i < n_t - 1:
            c.add("h", 0)
    return c


def parallel_t(n: int = 4, layers: int = 4) -> Circuit:
    """T on every qubit in each layer. T gates on a qubit commute with each other's pending S, so none
    waits for the decoder: many independent T gates. Probes the factory-limited regime."""
    c = Circuit(f"parallel_t{n}x{layers}", n)
    for _ in range(layers):
        for q in range(n):
            c.add("t", q)
    return c


def bernstein_vazirani(n: int = 6, secret: int | None = None) -> Circuit:
    """Clifford-only: n data qubits and one ancilla. Shows sweep and transport cost without magic states."""
    secret = (2 ** n - 1) // 3 if secret is None else secret
    c = Circuit(f"bv{n}", n + 1)
    anc = n
    c.add("x", anc)
    for q in range(n + 1):
        c.add("h", q)
    for q in range(n):
        if (secret >> (n - 1 - q)) & 1:
            c.add("cx", q, anc)
    for q in range(n):
        c.add("h", q)
    return c


# ---- circuits built with Qiskit's library (needs qiskit) -------------------------------------

def _from_qiskit_obj(qc, name: str) -> Circuit:
    from .qiskit_adapter import from_qiskit
    return from_qiskit(qc.decompose(reps=3), name=name)


def _qiskit_lib():
    import warnings
    warnings.filterwarnings("ignore", category=DeprecationWarning)
    from qiskit.circuit import library
    return library


def qk_cdkm_adder(n: int = 3) -> Circuit:
    """Qiskit CDKMRippleCarryAdder (Cuccaro-Draper-Kutin-Moulton ripple carry), kind='half'."""
    return _from_qiskit_obj(_qiskit_lib().CDKMRippleCarryAdder(n, kind="half"), f"qk_cdkm{n}")


def qk_vbe_adder(n: int = 3) -> Circuit:
    """Qiskit VBERippleCarryAdder (Vedral-Barenco-Ekert), kind='half'."""
    return _from_qiskit_obj(_qiskit_lib().VBERippleCarryAdder(n, kind="half"), f"qk_vbe{n}")


def qk_draper_adder(n: int = 3) -> Circuit:
    """Qiskit DraperQFTAdder, kind='half'."""
    return _from_qiskit_obj(_qiskit_lib().DraperQFTAdder(n, kind="half"), f"qk_draper{n}")


def qk_rgqft_multiplier(n: int = 2) -> Circuit:
    """Qiskit RGQFTMultiplier (QFT-based multiplier, rotation-heavy)."""
    return _from_qiskit_obj(_qiskit_lib().RGQFTMultiplier(n), f"qk_rgqft_mult{n}")


def qk_hrs_multiplier(n: int = 2) -> Circuit:
    """Qiskit HRSCumulativeMultiplier (adder-based multiplier)."""
    return _from_qiskit_obj(_qiskit_lib().HRSCumulativeMultiplier(n), f"qk_hrs_mult{n}")


def qk_quantum_volume(n: int = 4, seed: int = 1) -> Circuit:
    """Qiskit QuantumVolume: random SU(4) layers, decomposed into rotations and CNOTs."""
    return _from_qiskit_obj(_qiskit_lib().QuantumVolume(n, seed=seed), f"qk_qv{n}")


def qk_iqp(n: int = 4, seed: int = 1) -> Circuit:
    """Qiskit IQP circuit with random integer interactions (diagonal, T/S-rich)."""
    import random
    rng = random.Random(seed)
    m = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            m[i][j] = m[j][i] = rng.randint(0, 7)
    return _from_qiskit_obj(_qiskit_lib().IQP(m), f"qk_iqp{n}")


def qk_hidden_linear_function(n: int = 6, seed: int = 1) -> Circuit:
    """Qiskit HiddenLinearFunction (Clifford: H, CZ, S) on a random symmetric adjacency matrix."""
    import random
    rng = random.Random(seed)
    adj = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            adj[i][j] = adj[j][i] = rng.randint(0, 1)
    return _from_qiskit_obj(_qiskit_lib().HiddenLinearFunction(adj), f"qk_hlf{n}")


CATALOGUE: dict[str, tuple[Callable[..., Circuit], str]] = {
    # primitives
    "toffoli": (toffoli, "Clifford+T Toffoli: 7 T, 6 CNOT, 2 H"),
    "ccz": (ccz, "doubly-controlled Z, 7 T"),
    "mcx": (mcx, "multi-controlled X, v-chain (n_controls)"),
    "mcz": (mcz, "multi-controlled Z, v-chain (n_controls)"),
    # Clifford only
    "ghz": (ghz, "GHZ state, Clifford only (n)"),
    "bernstein_vazirani": (bernstein_vazirani, "Bernstein-Vazirani, Clifford only (n, secret)"),
    # arithmetic
    "cuccaro_adder": (cuccaro_adder, "ripple-carry adder, T-serial (n)"),
    "qft_adder": (qft_adder, "Draper QFT adder, rotation-heavy (n)"),
    # algorithms
    "qft": (qft, "quantum Fourier transform, rotation-heavy (n, approx_degree)"),
    "qpe": (qpe, "phase estimation of a phase gate (n_counting, phase)"),
    "grover": (grover, "Grover search with multi-controlled Z oracle (n, marked, iterations)"),
    "ising_trotter": (ising_trotter, "transverse-field Ising, first-order Trotter (n, steps, dt, J, h)"),
    "hea": (hea, "hardware-efficient ansatz, Ry + CNOT ladder (n, layers, seed)"),
    # scheduler probes
    "random_clifford_t": (random_clifford_t, "unstructured Clifford+T baseline (n, depth, t_fraction, seed)"),
    "t_ladder": (t_ladder, "T H T H … on one qubit: reaction-limited probe (n_t)"),
    "parallel_t": (parallel_t, "independent T gates on many qubits: factory-limited probe (n, layers)"),
    # from Qiskit's circuit library (needs qiskit)
    "qk_cdkm_adder": (qk_cdkm_adder, "Qiskit CDKM ripple-carry adder (n)"),
    "qk_vbe_adder": (qk_vbe_adder, "Qiskit VBE ripple-carry adder (n)"),
    "qk_draper_adder": (qk_draper_adder, "Qiskit Draper QFT adder (n)"),
    "qk_rgqft_multiplier": (qk_rgqft_multiplier, "Qiskit QFT-based multiplier (n)"),
    "qk_hrs_multiplier": (qk_hrs_multiplier, "Qiskit HRS cumulative multiplier (n)"),
    "qk_quantum_volume": (qk_quantum_volume, "Qiskit Quantum Volume circuit (n, seed)"),
    "qk_iqp": (qk_iqp, "Qiskit IQP circuit (n, seed)"),
    "qk_hidden_linear_function": (qk_hidden_linear_function, "Qiskit hidden linear function, Clifford (n, seed)"),
}


def build(name: str, **kwargs) -> Circuit:
    if name not in CATALOGUE:
        raise KeyError(f"unknown built-in circuit {name!r}; options: {sorted(CATALOGUE)}")
    return CATALOGUE[name][0](**kwargs)
