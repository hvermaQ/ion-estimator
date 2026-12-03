#!/usr/bin/env python3
"""Cross-check of Stim on Selene (decision 70g): the same circuit, a second simulator.

A Stim circuit of ours is translated gate by gate into a Guppy program in which every noise channel is
an explicit, seeded draw inside the program (the method qec-timing validated against Stim, 18 of 18
points). Selene's stabilizer simulator runs it; the measurement record comes back, Stim's own converter
turns it into detection events and observables, and the same matching decoder corrects it. The logical
failure fraction is then compared with Stim's on the same circuit.

    noise channel        in the program
    X_ERROR(p)           with probability p: X
    Z_ERROR(p)           with probability p: Z
    DEPOLARIZE1(p)       with probability p: X, Y or Z, each a third
    DEPOLARIZE2(p)       with probability p: one of the 15 non-identity Pauli pairs, each a fifteenth

Rules kept from qec-timing: one RNG per program, borrowed by every helper; shot k seeded seed + k;
measurements read with project_z so the qubit stays (Stim's M keeps it too).

Qubits sit in two arrays, data and helpers, because one array cannot lend two of its qubits to one CX;
every CX of our circuits joins a data qubit and a helper.

Needs the environment `.venv-selene` (guppylang 1.1.1, selene-sim 0.3.2, stim, pymatching, sinter),
outermost directory. From ion-estimator/:

    .venv-selene/bin/python -m sims.selene_check --shots 20000
Writes sims/results/selene_check_<time>.yaml (a new file each time).
"""

from __future__ import annotations

import argparse
import datetime
import math
import sys
from pathlib import Path

import numpy as np
import stim

OPS = {"R": 0, "RX": 1, "H": 2, "CX": 3, "M": 4, "MX": 5, "X_ERROR": 6, "Z_ERROR": 7,
       "DEPOLARIZE1": 8, "DEPOLARIZE2": 9}
SKIP = {"TICK", "QUBIT_COORDS", "DETECTOR", "OBSERVABLE_INCLUDE", "SHIFT_COORDS"}
WORD = 64


def op_table(circuit: stim.Circuit, data: list[int]):
    """The flattened circuit as rows (op, array, index, array2, index2, probability index), the
    probabilities, the size of each array and the number of measurements. Array 0: data; 1: helpers."""
    dset = set(data)
    qubits = sorted({t.value for inst in circuit.flattened() for t in inst.targets_copy()
                     if inst.name not in SKIP and t.is_qubit_target})
    helpers = [q for q in qubits if q not in dset]
    where = {q: (0, i) for i, q in enumerate(sorted(dset))} | {q: (1, i) for i, q in enumerate(helpers)}
    rows, probs, n_meas = [], [], 0
    for inst in circuit.flattened():
        name = inst.name
        if name in SKIP:
            continue
        if name not in OPS:
            raise ValueError(f"no translation for {name}")
        ts = [t.value for t in inst.targets_copy()]
        args = inst.gate_args_copy()
        pi = -1
        if args:
            probs.append(float(args[0]))
            pi = len(probs) - 1
        if name in ("CX", "DEPOLARIZE2"):
            for a, b in zip(ts[::2], ts[1::2]):
                (ra, ia), (rb, ib) = where[a], where[b]
                if ra == rb:
                    raise ValueError(f"{name} on two qubits of one array ({a}, {b})")
                rows.append((OPS[name], ra, ia, rb, ib, pi))
        else:
            for a in ts:
                ra, ia = where[a]
                rows.append((OPS[name], ra, ia, 0, 0, pi))
                if name in ("M", "MX"):
                    n_meas += 1
    return rows, probs, len(dset), len(helpers), n_meas


def build(circuit: stim.Circuit, data: list[int]):
    """A Selene stabilizer emulator of the circuit, and the number of measurements."""
    from guppylang import guppy
    from guppylang.std.array import array
    from guppylang.std.builtins import comptime, nat, output
    from guppylang.std.qsystem.random import RNG
    from guppylang.std.qsystem.utils import get_current_shot
    from guppylang.std.quantum import cx, h, project_z, qubit, reset, x, y, z, discard_array

    rows, probs, n_d, n_h, n_meas = op_table(circuit, data)
    flat = [v for r in rows for v in r]
    n_rows, n_words = len(rows), math.ceil(n_meas / WORD)
    probs = probs or [0.0]

    @guppy
    def pauli(q: qubit, k: int) -> None:
        if k == 1:
            x(q)
        elif k == 2:
            y(q)
        elif k == 3:
            z(q)

    @guppy
    def third(rng: RNG) -> int:
        u = rng.random_float()
        if u < 1.0 / 3.0:
            return 1
        if u < 2.0 / 3.0:
            return 2
        return 3

    @guppy
    def fifteenth(rng: RNG) -> int:
        # 1 ... 15, uniform: the index of a non-identity Pauli pair (first = k // 4, second = k % 4)
        u = rng.random_float() * 15.0
        k = 1
        while k < 15 and u >= float(k):
            k += 1
        return k

    @guppy
    def one(q: qubit, op: int, p: float, rng: RNG) -> bool:
        """A single-qubit row on q; returns the measured value for M and MX (False otherwise)."""
        m = False
        if op == 0:
            reset(q)
        elif op == 1:
            reset(q)
            h(q)
        elif op == 2:
            h(q)
        elif op == 4:
            m = project_z(q).read()
        elif op == 5:
            h(q)
            m = project_z(q).read()
            h(q)
        elif op == 6:
            if rng.random_float() < p:
                x(q)
        elif op == 7:
            if rng.random_float() < p:
                z(q)
        elif op == 8:
            if rng.random_float() < p:
                pauli(q, third(rng))
        return m

    @guppy
    def program(seed: int) -> None:
        rng = RNG(seed + int(get_current_shot()))
        d = array(qubit() for _ in range(comptime(n_d)))
        hq = array(qubit() for _ in range(comptime(n_h)))
        words = array(nat(0) for _ in range(comptime(n_words)))
        n = 0
        for r in range(comptime(n_rows)):
            op = comptime(flat)[6 * r]
            ra = comptime(flat)[6 * r + 1]
            ia = comptime(flat)[6 * r + 2]
            rb = comptime(flat)[6 * r + 3]
            ib = comptime(flat)[6 * r + 4]
            pi = comptime(flat)[6 * r + 5]
            p = 0.0
            if pi >= 0:
                p = comptime(probs)[pi]
            if op == 3:
                if ra == 0:
                    cx(d[ia], hq[ib])
                else:
                    cx(hq[ia], d[ib])
            elif op == 9:
                if rng.random_float() < p:
                    k = fifteenth(rng)
                    if ra == 0:
                        pauli(d[ia], k // 4)
                        pauli(hq[ib], k % 4)
                    else:
                        pauli(hq[ia], k // 4)
                        pauli(d[ib], k % 4)
            else:
                m = False
                if ra == 0:
                    m = one(d[ia], op, p, rng)
                else:
                    m = one(hq[ia], op, p, rng)
                if op == 4 or op == 5:
                    if m:
                        w = n // comptime(WORD)
                        words[w] = words[w] | (nat(1) << nat(n % comptime(WORD)))
                    n += 1
        output("m", words)
        discard_array(d)
        discard_array(hq)
        rng.discard()

    return program.emulator(n_qubits=n_d + n_h).stabilizer_sim(), n_meas, n_words


def run_selene(circuit: stim.Circuit, data: list[int], shots: int, seed: int) -> np.ndarray:
    """Measurement record (shots x measurements) from Selene."""
    emu, n_meas, n_words = build(circuit, data)
    res = emu.with_shots(shots).with_seed(seed).run(seed=seed)
    out = np.zeros((shots, n_meas), dtype=bool)
    for k, shot in enumerate(res.results):
        words = np.asarray(shot.collate_tags()["m"], dtype=np.uint64).reshape(-1)
        bits = ((words[:, None] >> np.arange(WORD, dtype=np.uint64)) & np.uint64(1)).astype(bool).reshape(-1)
        out[k] = bits[:n_meas]
    return out


def failures(circuit: stim.Circuit, meas: np.ndarray) -> int:
    """Decoded logical failures of a measurement record."""
    import pymatching
    det, obs = circuit.compile_m2d_converter().convert(measurements=meas, separate_observables=True)
    m = pymatching.Matching.from_detector_error_model(circuit.detector_error_model(decompose_errors=True))
    return int(np.sum(np.any(m.decode_batch(det) != obs, axis=1)))


def stim_failures(circuit: stim.Circuit, shots: int, seed: int) -> int:
    meas = circuit.compile_sampler(seed=seed).sample(shots)
    return failures(circuit, meas)


# the points checked: (d, basis, gamma in units of 1/T2, f in Hz, tau in s), at gen3 scaled to p_2q = 2e-3
POINTS = [(3, "X", 0.0, 0.0, 0.0), (3, "X", 1.0, 0.0, 0.073), (3, "X", 0.0, 0.1, 0.033),
          (3, "X", 10.0, 1.0, 0.004), (3, "Z", 0.0, 0.0, 0.0), (5, "X", 1.0, 0.0, 0.1)]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--shots", type=int, default=20_000, help="Selene shots per point")
    ap.add_argument("--stim-shots", type=int, default=1_000_000)
    ap.add_argument("--seed", type=int, default=7_000_000)
    ap.add_argument("--p", type=float, default=2e-3)
    a = ap.parse_args(argv)
    import yaml

    from . import noise as noise_mod
    from .experiments.interval import scaled_noise
    from .memory import memory_circuit
    from .surface import Patch

    T2 = noise_mod.hardware(3).T2
    rows = []
    for i, (d, basis, g_rel, f, tau) in enumerate(POINTS):
        nz, _ = scaled_noise(3, a.p, g_rel / T2, f)
        c = memory_circuit(d, 3 * d, basis, nz, t_wait=tau)
        data = Patch(d).data_qubits
        fs = failures(c, run_selene(c, data, a.shots, a.seed + 1000 * i))
        ft = stim_failures(c, a.stim_shots, a.seed + 1000 * i)
        ps, pt = fs / a.shots, ft / a.stim_shots
        sig = math.hypot(math.sqrt(max(ps * (1 - ps), 1e-12) / a.shots), math.sqrt(max(pt * (1 - pt), 1e-12) / a.stim_shots))
        z = (ps - pt) / sig
        rows.append({"d": d, "basis": basis, "gamma_rel": g_rel, "f": f, "tau": tau, "selene": [fs, a.shots],
                     "stim": [ft, a.stim_shots], "P_selene": ps, "P_stim": pt, "z": float(z)})
        print(f"d={d} {basis} gamma={g_rel:g}/T2 f={f:g}Hz tau={tau * 1e3:g}ms: Selene {fs}/{a.shots} = {ps:.4f}, "
              f"Stim {ft}/{a.stim_shots} = {pt:.4f}  ({z:+.1f} sigma)")
    chi2 = sum(r["z"] ** 2 for r in rows)
    print(f"chi2 = {chi2:.1f} over {len(rows)} points")
    out = Path(__file__).resolve().parent / "results" / f"selene_check_{datetime.datetime.now():%Y%m%d_%H%M%S}.yaml"
    if out.exists():
        raise FileExistsError(out)
    import importlib.metadata as md
    out.write_text(yaml.safe_dump({"check": "Stim against Selene on the interval circuit (decision 70g)",
                                   "noise": "gen3", "p_sim": a.p, "chi2": float(chi2), "points": rows,
                                   "versions": {k: md.version(k) for k in ("guppylang", "selene-sim", "stim")},
                                   "date": datetime.date.today().isoformat()}, sort_keys=False))
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
