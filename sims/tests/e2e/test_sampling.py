"""L4 (sims, opt-in): sampling end to end with the decoders; statistical, so tolerant."""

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
from sims.cnot import cnot_circuit
from sims.decoders import OrderedMatching, _faults
from sims.fit import fit_threshold
from sims.experiments.idle import weight
from sims.timing import decode_seconds, fit_scaling

def _error_rate(c, shots, seed=3):
    m = pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True))
    det, obs = c.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True)
    return float((m.decode_batch(det)[:, 0] != obs[:, 0]).mean())

def _rate(circuit, shots=60_000, seed=7):
    dec = OrderedMatching().compile_decoder_for_dem(dem=circuit.detector_error_model())
    det, obs = circuit.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True, bit_packed=True)
    return float((dec.decode_shots_bit_packed(bit_packed_detection_event_data=det) != obs).any(axis=1).mean())


def test_waiting_raises_the_x_basis_error_only():
    # dephasing (Z errors) flips logical X, not logical Z
    nz = noise.generation(0, 3)
    t = 0.5 * nz.p_2q / nz.idle_rate                      # a wait worth half the two-qubit error
    x0, x1 = (_error_rate(memory_circuit(3, 9, "X", nz, t_wait=w), 100_000) for w in (0.0, t))
    z0, z1 = (_error_rate(memory_circuit(3, 9, "Z", nz, t_wait=w), 100_000) for w in (0.0, t))
    assert x1 > 1.2 * x0
    assert abs(z1 - z0) < 5 * math.sqrt(2 * z0 / 100_000)


def test_matching_and_the_belief_propagation_variants_run_and_roughly_agree():
    c = memory_circuit(3, 9, "Z", noise.uniform(4e-3))
    rows = collect([task(c, d=3)], ["pymatching"], max_shots=20_000, max_errors=10_000, workers=2)
    rows += collect([task(c, whole_faults=True, d=3)], ["bposd", "bplsd", "belieffind"], max_shots=20_000,
                    max_errors=10_000, workers=2)
    r = {x["decoder"]: x["errors"] / x["shots"] for x in rows}
    assert set(r) == {"pymatching", "bposd", "bplsd", "belieffind"}
    for name in ("bposd", "bplsd", "belieffind"):
        # bplsd runs about 2.3x matching here; at 20,000 shots the ratio wandered past 2.5 once (2026-11-23)
        assert 0.4 < r[name] / r["pymatching"] < 3.5, name


def test_cnots_cost_error_and_distance_still_helps():
    p = 3e-3
    ref3, cn3 = (_rate(cnot_circuit(3, 9, "Z", noise.uniform(p), with_cnot=w)) for w in (False, True))
    cn5 = _rate(cnot_circuit(5, 15, "Z", noise.uniform(p)))
    assert 1.3 * ref3 < cn3 < 4 * ref3          # a CNOT per round costs, but not an order of magnitude
    assert cn5 < cn3                            # below threshold: a larger distance is better


def test_sampling_with_ordered_and_hypergraph_decoders():
    c = cnot_circuit(3, 6, "X", noise.uniform(3e-3))
    rows = collect([task(c, whole_faults=True, d=3)], ["ordered", "bposd"], max_shots=20_000, max_errors=10_000, workers=2)
    r = {x["decoder"]: x["errors"] / x["shots"] for x in rows}
    assert set(r) == {"ordered", "bposd"} and all(0 < v < 0.2 for v in r.values())
    assert 0.3 < r["bposd"] / r["ordered"] < 2


def test_idle_weight_is_one_when_the_estimators_formula_holds():
    A, p_th, p, w = 0.04, 0.011, 2e-3, 0.3
    for d in (3, 5, 7):
        k = (d + 1) / 2
        y0, yw = A * (p / p_th) ** k, A * (p * (1 + w) / p_th) ** k            # p_eff = p + idle/T2
        c, err = weight(y0, 0.01 * y0, yw, 0.01 * yw, d, w)
        assert c == pytest.approx(1.0) and 0 < err < 0.1
        half = A * (p * (1 + 0.5 * w) / p_th) ** k                             # waiting counted at half weight
        assert weight(y0, 0.01 * y0, half, 0.01 * half, d, w)[0] == pytest.approx(0.5)


def test_decode_time_is_measured_for_every_decoder_and_grows_with_distance():
    nz = noise.generation(0)
    t3 = decode_seconds(memory_circuit(3, 9, "Z", nz), "pymatching", shots=5000)
    t7 = decode_seconds(memory_circuit(7, 21, "Z", nz), "pymatching", shots=5000)
    assert 0 < t3 < t7 < 1e-3
    joint = decode_seconds(cnot_circuit(3, 9, "Z", nz), "ordered", shots=2000, whole_faults=True)
    assert 0 < joint < 1e-2
    for name in ("bposd", "bplsd", "belieffind"):
        slow = decode_seconds(memory_circuit(3, 9, "Z", nz), name, shots=200, whole_faults=True, repeats=1)
        assert math.isfinite(slow) and slow > t3, name
