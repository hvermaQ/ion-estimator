"""L2 (sims): the transversal-CNOT circuit, its checks, and the refresh variant."""

import warnings
import numpy as np
import pytest
from ion_estimator import qec
from sims import noise
from sims.cnot import cnot_circuit
from sims.decoders import OrderedMatching, _faults
from sims.fit import fit_threshold
from sims.sample import collect, task
from dataclasses import replace
import stim
from sims.memory import memory_circuit
from sims.surface import Patch, is_herald

def _rate(circuit, shots=60_000, seed=7):
    dec = OrderedMatching().compile_decoder_for_dem(dem=circuit.detector_error_model())
    det, obs = circuit.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True, bit_packed=True)
    return float((dec.decode_shots_bit_packed(bit_packed_detection_event_data=det) != obs).any(axis=1).mean())


@pytest.mark.parametrize("basis", ["Z", "X"])
@pytest.mark.parametrize("rpc", [1, 2])
def test_checks_and_logical_values_are_fixed_without_noise(basis, rpc):
    d, steps = 3, 4
    c = cnot_circuit(d, steps, basis, noise.uniform(0), rpc)
    assert c.num_qubits == 2 * qec.ions_per_patch(d)
    n_cx = sum(len(i.targets_copy()) // 2 for i in c.flattened() if i.name == "CX")
    assert n_cx == 2 * (steps * rpc + 1) * qec.round_gate_count(d) + steps * d * d   # rounds, plus d² per CNOT
    det, obs = c.compile_detector_sampler(seed=1).sample(200, separate_observables=True)
    assert not det.any() and not obs.any()
    cnot_circuit(d, steps, basis, noise.uniform(1e-3), rpc).detector_error_model()    # Stim rejects loose checks


def test_a_cnot_makes_faults_that_fire_checks_in_both_patches():
    def both(c):
        dem = c.detector_error_model()
        xy = dem.get_detector_coordinates()
        return sum(1 for _, dets, _ in _faults(dem) if len({int(xy[k][3]) for k in dets}) == 2)
    assert both(cnot_circuit(3, 3, "Z", noise.uniform(1e-3), with_cnot=False)) == 0
    assert both(cnot_circuit(3, 3, "Z", noise.uniform(1e-3))) > 100


def test_without_cnots_ordered_decoding_is_plain_matching():
    import pymatching
    c = cnot_circuit(3, 9, "Z", noise.uniform(4e-3), with_cnot=False)
    m = pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True))
    det, obs = c.compile_detector_sampler(seed=7).sample(60_000, separate_observables=True)
    plain = float((m.decode_batch(det) != obs).any(axis=1).mean())
    assert _rate(c) == pytest.approx(plain, rel=0.15)


def test_refresh_variant_adds_one_round_per_step_and_stays_deterministic():
    nz = noise.generation(3, scale=20)
    d, steps = 3, 2
    direct = cnot_circuit(d, steps, "Z", nz, t_before=0.01)
    refresh = cnot_circuit(d, steps, "Z", nz, t_before=0.01, refresh=True)
    helpers = 2 * (d * d - 1)
    assert refresh.num_measurements - direct.num_measurements == steps * helpers
    for c in (direct, refresh):
        assert c.detector_error_model() is not None
    assert str(cnot_circuit(d, steps, "Z", nz)) == str(cnot_circuit(d, steps, "Z", nz, t_before=0.0, refresh=False))
