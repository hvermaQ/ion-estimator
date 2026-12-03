"""L2 (sims): the memory circuit is the estimator's round; erasures in the builder."""

import math
import warnings
import numpy as np
import pymatching
import pytest
import stim
from ion_estimator import qec
from sims import noise
from sims.fit import fit_power_law, per_round, rate
from sims.memory import memory_circuit
from sims.sample import collect, task
from sims.surface import Patch
from dataclasses import replace
from sims.cnot import cnot_circuit
from sims.surface import Patch, is_herald

def _error_rate(c, shots, seed=3):
    m = pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True))
    det, obs = c.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True)
    return float((m.decode_batch(det)[:, 0] != obs[:, 0]).mean())


@pytest.mark.parametrize("d", [3, 5])
@pytest.mark.parametrize("basis", ["Z", "X"])
def test_memory_circuit_is_the_estimators_round(d, basis):
    c = memory_circuit(d, 4, basis, noise.uniform(0))
    assert c.num_qubits == qec.ions_per_patch(d)
    n_cx = sum(len(i.targets_copy()) // 2 for i in c.flattened() if i.name == "CX")
    assert n_cx == 4 * qec.round_gate_count(d)
    assert c.num_detectors == (d * d - 1) // 2 + 3 * (d * d - 1) + (d * d - 1) // 2
    # without noise no check fires and the logical value is kept (Stim also rejects any check or
    # observable that is not fixed, when it builds the error model)
    det, obs = c.compile_detector_sampler(seed=1).sample(100, separate_observables=True)
    assert not det.any() and not obs.any()
    memory_circuit(d, 4, basis, noise.uniform(1e-3)).detector_error_model(decompose_errors=True)


def test_layers_touch_each_qubit_once():
    p = Patch(5)
    for layer in p.layers:
        qs = [q for pair in layer for q in pair]
        assert len(qs) == len(set(qs))
    assert sorted(p.data_qubits + p.ancillas) == list(range(49))


def test_waiting_adds_dephasing_on_data_only():
    nz = noise.generation(0)
    c0, c1 = (memory_circuit(3, 2, "X", nz, t_wait=t) for t in (0.0, 0.5))
    z0, z1 = ([i.gate_args_copy()[0] for i in c if i.name == "Z_ERROR" and len(i.targets_copy()) == 9]
              for c in (c0, c1))
    # the X-basis preparation error is also a Z error on the nine data qubits; the wait is the larger one
    assert max(z1) == pytest.approx((0.5 + nz.t_visit_fixed) / 110)
    assert max(z0) == pytest.approx(nz.p_reset)


def test_agrees_with_stims_reference_circuit_under_uniform_noise():
    p, d, shots = 5e-3, 3, 200_000
    ours = _error_rate(memory_circuit(d, 9, "Z", noise.uniform(p)), shots)
    ref = _error_rate(stim.Circuit.generated(
        "surface_code:rotated_memory_z", distance=d, rounds=9, after_clifford_depolarization=p,
        before_measure_flip_probability=p, after_reset_flip_probability=p), shots)
    sigma = math.sqrt(2 * ref * (1 - ref) / shots)
    assert abs(ours - ref) < 5 * sigma


def test_no_erasure_leaves_circuits_unchanged():
    nz = noise.generation(3, scale=20)
    assert nz.p_erase == 0.0
    c = memory_circuit(3, 3, "Z", nz)
    assert "HERALDED_ERASE" not in str(c)


def test_erasure_adds_one_herald_detector_per_erased_qubit():
    d, rounds = 3, 3
    nz = replace(noise.generation(3, scale=20), p_erase=1e-3)
    c = memory_circuit(d, rounds, "X", nz)
    coords = c.get_detector_coordinates()
    heralds = [k for k, v in coords.items() if is_herald(v)]
    # per round: every data qubit once (the wait) and both qubits of every pair in the four CNOT layers
    p = Patch(d)
    per_round = d * d + sum(2 * len(layer) for layer in p.layers)
    assert len(heralds) == rounds * per_round
    # every detector is deterministic; erasures need Stim's disjoint-error approximation, and decompose
    # into graphlike pieces (each herald its own component), which the heralded matching decoder relies on
    assert c.detector_error_model(approximate_disjoint_errors=True) is not None
    assert c.detector_error_model(approximate_disjoint_errors=True, decompose_errors=True) is not None


def test_heralded_erase_is_a_measurement_record():
    c = stim.Circuit("HERALDED_ERASE(0.5) 0\nDETECTOR rec[-1]")
    assert c.num_measurements == 1 and c.num_detectors == 1
