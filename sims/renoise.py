"""Putting our noise model onto a circuit written by someone else.

The published circuits (hook injection, in-place Y basis, cultivation) come with their authors' noise
built in. `renoise` strips it and applies decision 68b, operation by operation:

    two-qubit gate        two-qubit depolarizing error p_2q after it
    single-qubit gate     depolarizing error p_1q after it
    reset                 wrong state with probability p_reset
    measurement           result flipped with probability p_meas
    waiting               a Z error of probability t / T2, per layer (the circuit's TICKs mark layers):
                            a layer with two-qubit gates   every qubit waits t_layer (as in our round)
                            a layer with only single-qubit gates   the untouched qubits wait t_1q
                            a layer with a measurement or reset    the other qubits wait the visit's fixed
                              time (cooling, readout, reset) plus `t_wait`: our stand-in for "once per round"

Gates controlled by an earlier measurement result are classical corrections and get no error.
Multi-qubit Pauli measurements (MPP) are left noiseless: the authors use them as ideal preparations
and verifications, not as machine operations. The gate layout stays the authors' (a square grid),
so the number of layers per round is theirs, not our round's four.
"""

from __future__ import annotations

import stim

from .noise import Noise

_RESET_ERROR = {"R": "X_ERROR", "RZ": "X_ERROR", "RX": "Z_ERROR", "RY": "X_ERROR"}
_MEASURE_ERROR = {"M": "X_ERROR", "MZ": "X_ERROR", "MX": "Z_ERROR", "MY": "X_ERROR"}
_MEASURE_RESET = {"MR": ("M", "R"), "MRZ": ("M", "R"), "MRX": ("MX", "RX"), "MRY": ("MY", "RY")}
_ANNOTATIONS = {"DETECTOR", "OBSERVABLE_INCLUDE", "QUBIT_COORDS", "SHIFT_COORDS", "TICK"}


def renoise(circuit: stim.Circuit, noise: Noise, t_wait: float = 0.0) -> stim.Circuit:
    clean = circuit.without_noise().flattened()
    qubits = sorted({t.value for inst in clean if inst.name not in _ANNOTATIONS
                     for t in inst.targets_copy() if t.is_qubit_target or t.is_x_target or t.is_y_target or t.is_z_target})
    out = stim.Circuit()
    layer: list[stim.CircuitInstruction] = []

    def add(name: str, targets, p: float) -> None:
        targets = list(targets)
        if targets and p > 0:
            out.append(name, targets, p)

    def flush() -> None:
        two_qubit = measured = False
        touched: set[int] = set()
        for inst in layer:
            name = inst.name
            if name in _ANNOTATIONS:
                out.append(inst)
                continue
            if name == "MPP":
                out.append(inst)                         # ideal by the authors' design
                continue
            targets = inst.targets_copy()
            if any(not t.is_qubit_target for t in targets):
                # a gate controlled by an earlier measurement result: a classical correction, done in
                # software (the Pauli frame), so it adds no error and no waiting
                out.append(inst)
                continue
            qs = [t.value for t in targets]
            touched.update(qs)
            if name in _MEASURE_RESET:
                m, r = _MEASURE_RESET[name]
                add(_MEASURE_ERROR[m], qs, noise.p_meas)
                out.append(inst)
                add(_RESET_ERROR[r], qs, noise.p_reset)
                measured = True
            elif name in _MEASURE_ERROR:
                add(_MEASURE_ERROR[name], qs, noise.p_meas)
                out.append(inst)
                measured = True
            elif name in _RESET_ERROR:
                out.append(inst)
                add(_RESET_ERROR[name], qs, noise.p_reset)
                measured = True
            else:
                data = stim.gate_data(name)
                if not data.is_unitary:
                    raise ValueError(f"renoise does not know the operation {name}")
                out.append(inst)
                if data.is_two_qubit_gate:
                    add("DEPOLARIZE2", qs, noise.p_2q)
                    two_qubit = True
                else:
                    add("DEPOLARIZE1", qs, noise.p_1q)
        if two_qubit:
            add("Z_ERROR", qubits, noise.idle(noise.t_layer))
        elif measured:
            add("Z_ERROR", [q for q in qubits if q not in touched],
                noise.idle(noise.t_cool + noise.t_measure + noise.t_reset + t_wait))
        elif touched:
            add("Z_ERROR", [q for q in qubits if q not in touched], noise.idle(noise.t_1q))
        layer.clear()

    for inst in clean:
        if inst.name == "TICK":
            flush()
            out.append("TICK")
        else:
            layer.append(inst)
    flush()
    return out
