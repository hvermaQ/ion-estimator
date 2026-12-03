"""L3 (sims): distance d and the faults the decoders must correct."""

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
import random
from sims.decoders import OrderedMatching

def _decode(circuit, syndromes):
    dem = circuit.detector_error_model()
    dec = OrderedMatching().compile_decoder_for_dem(dem=dem)
    out = dec.decode_shots_bit_packed(bit_packed_detection_event_data=np.packbits(syndromes, axis=1, bitorder="little"))
    return np.unpackbits(out, axis=1, bitorder="little")[:, :dem.num_observables]

UNIFORM = noise.uniform(1e-3)

def faults(dem):
    """(detectors, observables) of every fault, components XORed together."""
    out = []
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        dets, obs = set(), set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                obs ^= {t.val}
        out.append((frozenset(dets), frozenset(obs)))
    return out

def decode_fn(circuit):
    dem = circuit.detector_error_model(decompose_errors=True)
    m = pymatching.Matching.from_detector_error_model(dem)
    n_det, n_obs = dem.num_detectors, dem.num_observables

    def decode(dets):
        syn = np.zeros(n_det, dtype=np.uint8)
        syn[list(dets)] = 1
        return frozenset(np.flatnonzero(m.decode(syn)).tolist()) if n_obs else frozenset()
    return dem, decode


@pytest.mark.parametrize("d", [3, 5])
@pytest.mark.parametrize("basis", ["Z", "X"])
def test_fewest_faults_for_a_logical_error_is_d(d, basis):
    for nz in (noise.uniform(1e-3), noise.generation(0, 2)):
        c = memory_circuit(d, 3, basis, nz, t_wait=0.01)
        assert len(c.shortest_graphlike_error()) == d


@pytest.mark.parametrize("d", [3, 5])
def test_fewest_faults_for_a_logical_error_is_still_d(d):
    c = cnot_circuit(d, 3, "Z", noise.uniform(1e-3))
    err = c.search_for_undetectable_logical_errors(
        dont_explore_detection_event_sets_with_size_above=6, dont_explore_edges_with_degree_above=6,
        dont_explore_edges_increasing_symptom_degree=False)
    assert len(err) == d


@pytest.mark.parametrize("basis", ["Z", "X"])
def test_ordered_decoder_corrects_every_single_fault(basis):
    c = cnot_circuit(3, 4, basis, noise.generation(0, 2), 1, t_wait=0.01)
    dem = c.detector_error_model()
    faults = list(_faults(dem))
    syn = np.zeros((len(faults), dem.num_detectors), dtype=np.uint8)
    obs = np.zeros((len(faults), dem.num_observables), dtype=np.uint8)
    for i, (_, dets, o) in enumerate(faults):
        syn[i, list(dets)] = 1
        obs[i, list(o)] = 1
    assert (_decode(c, syn) == obs).all()


def test_ordered_decoder_corrects_pairs_of_faults_at_distance_5():
    c = cnot_circuit(5, 3, "Z", noise.uniform(1e-3))
    dem = c.detector_error_model()
    faults = list(_faults(dem))
    rng = np.random.default_rng(0)
    pairs = rng.integers(0, len(faults), size=(20_000, 2))
    syn = np.zeros((len(pairs), dem.num_detectors), dtype=np.uint8)
    obs = np.zeros((len(pairs), dem.num_observables), dtype=np.uint8)
    for n, pair in enumerate(pairs):
        for k in pair:
            _, dets, o = faults[k]
            syn[n, list(dets)] ^= 1
            obs[n, list(o)] ^= 1
    assert (_decode(c, syn) == obs).all()


@pytest.mark.parametrize("basis", "ZX")
@pytest.mark.parametrize("d", [3, 5, 7])
def test_memory_circuit_has_distance_d(d, basis):
    c = memory_circuit(d, d, basis, UNIFORM)
    assert len(c.shortest_graphlike_error()) == d


@pytest.mark.parametrize("basis", "ZX")
@pytest.mark.parametrize("d", [3, 5])
def test_generation_noise_keeps_distance_d(d, basis):
    c = memory_circuit(d, d, basis, noise.generation(3, scale=20))
    assert len(c.shortest_graphlike_error()) == d


@pytest.mark.parametrize("basis", "ZX")
def test_transversal_cnot_circuit_has_distance_d(basis):
    d = 3
    c = cnot_circuit(d, 2, basis, UNIFORM)
    errs = c.search_for_undetectable_logical_errors(
        dont_explore_detection_event_sets_with_size_above=4, dont_explore_edges_with_degree_above=4,
        dont_explore_edges_increasing_symptom_degree=False)
    assert len(errs) == d


@pytest.mark.parametrize("basis", "ZX")
@pytest.mark.parametrize("d", [3, 5])
def test_matching_corrects_every_single_fault(d, basis):
    dem, decode = decode_fn(memory_circuit(d, d, basis, UNIFORM))
    wrong = [(dets, obs) for dets, obs in faults(dem) if decode(dets) != obs]
    assert not wrong, f"{len(wrong)} single faults miscorrected"


@pytest.mark.parametrize("basis", "ZX")
def test_some_pair_of_faults_defeats_matching_at_d3(basis):
    dem, decode = decode_fn(memory_circuit(3, 3, basis, UNIFORM))
    fs = [f for f in faults(dem) if f[0]]
    rng = random.Random(0)
    for _ in range(20000):
        (d1, o1), (d2, o2) = rng.sample(fs, 2)
        if decode(d1 ^ d2) != (o1 ^ o2):
            return
    pytest.fail("no pair of faults defeats matching at d = 3: the distance would be larger than 3")


@pytest.mark.parametrize("basis", "ZX")
def test_sampled_pairs_of_faults_are_corrected_at_d5(basis):
    dem, decode = decode_fn(memory_circuit(5, 5, basis, UNIFORM))
    fs = [f for f in faults(dem) if f[0]]
    rng = random.Random(1)
    wrong = 0
    for _ in range(3000):
        (d1, o1), (d2, o2) = rng.sample(fs, 2)
        wrong += decode(d1 ^ d2) != (o1 ^ o2)
    assert wrong == 0


@pytest.mark.parametrize("basis", "ZX")
def test_ordered_matching_corrects_every_single_fault_on_the_cnot_circuit(basis):
    c = cnot_circuit(3, 2, basis, UNIFORM)
    dem = c.detector_error_model()
    dec = OrderedMatching().compile_decoder_for_dem(dem=dem)
    fs = [f for f in faults(dem) if f[0] or f[1]]
    shots = np.zeros((len(fs), dem.num_detectors), dtype=np.uint8)
    for i, (dets, _) in enumerate(fs):
        shots[i, list(dets)] = 1
    pred = dec.decode_shots_bit_packed(bit_packed_detection_event_data=np.packbits(shots, axis=1, bitorder="little"))
    pred = np.unpackbits(pred, axis=1, bitorder="little")[:, :dem.num_observables]
    wrong = [i for i, (_, obs) in enumerate(fs) if frozenset(np.flatnonzero(pred[i]).tolist()) != obs]
    assert not wrong, f"{len(wrong)} of {len(fs)} single faults miscorrected"


@pytest.mark.parametrize("d", [3, 5])
def test_noise_sits_where_the_noise_model_puts_it(d):
    rounds = 2
    nz = noise.generation(3, scale=20)
    c = memory_circuit(d, rounds, "Z", nz)
    p = Patch(d)
    counts = {"DEPOLARIZE2": 0, "DEPOLARIZE1": 0, "X_ERROR": 0, "Z_ERROR": 0}
    for inst in c.flattened():
        if inst.name in counts:
            counts[inst.name] += len(inst.targets_copy())
    cnots_per_round = sum(len(layer) for layer in p.layers)
    n_anc, n_x = len(p.ancillas), len(p.ancillas_of("X"))
    assert counts["DEPOLARIZE2"] == rounds * 2 * cnots_per_round
    assert counts["DEPOLARIZE1"] == rounds * 2 * n_x                  # the two basis changes of X helpers
    # resets of the data (once) and the helpers (each round), and every measurement
    assert counts["X_ERROR"] == d * d + rounds * n_anc + rounds * n_anc + d * d
    # idle: the wait on the data each round, and every qubit in each of the four layers
    assert counts["Z_ERROR"] == rounds * (d * d + 4 * p.n_qubits)


# --- v1.9: correlated matching (design decision 74) -------------------------------------------------------

def _misses(matching, dem, enable_correlations):
    fs = [f for f in faults(dem) if f[0] or f[1]]
    syn = np.zeros((len(fs), dem.num_detectors), dtype=np.uint8)
    obs = np.zeros((len(fs), dem.num_observables), dtype=np.uint8)
    for n, (dets, o) in enumerate(fs):
        syn[n, list(dets)] = 1
        obs[n, list(o)] = 1
    return int((matching.decode_batch(syn, enable_correlations=enable_correlations) != obs).any(axis=1).sum())


@pytest.mark.decision(74)
@pytest.mark.parametrize("d", [3, 5, 7])
@pytest.mark.parametrize("basis", "ZX")
def test_correlated_matching_corrects_every_single_fault_of_one_patch_from_distance_5(d, basis):
    """At d = 3 its second pass misleads it on a few single faults (4 and 6 of the Z and X memories, found
    2026-11-23; plain matching gets all right): the Y state's d = 3 figure is a little pessimistic."""
    from sims.decoders import clean_for_matching
    c = memory_circuit(d, d, basis, noise.generation(3, 2))
    m = pymatching.Matching.from_detector_error_model(
        clean_for_matching(c.detector_error_model(decompose_errors=True)), enable_correlations=True)
    assert _misses(m, c.detector_error_model(), False) == 0
    assert _misses(m, c.detector_error_model(), True) <= (10 if d == 3 else 0)


@pytest.mark.decision(74)
@pytest.mark.parametrize("basis", "ZX")
def test_correlated_matching_loses_distance_across_a_cnot(basis):
    """Why the CNOT keeps ordered matching (74d): Stim splits every fault at d = 3, yet correlated matching
    gets single faults wrong (the lone check of a three-check fault is paired with the boundary)."""
    from sims.decoders import clean_for_matching
    c = cnot_circuit(3, 3, basis, noise.generation(3, 2))
    m = pymatching.Matching.from_detector_error_model(
        clean_for_matching(c.detector_error_model(decompose_errors=True)), enable_correlations=True)
    assert _misses(m, c.detector_error_model(), True) > 10


# ---- heralded decoding (v1.7, decision 72.2) ----------------------------------------------------------

import dataclasses
from sims.decoders import CorrelatedMatching, HeraldedExact
from sims.experiments.erasure import check_patterns, herald_faults


def _erasure_circuit(d, basis, x=1.0, p=2e-3):
    nz = dataclasses.replace(noise.uniform(p), p_erase=x * p)
    return memory_circuit(d, d, basis, nz)


@pytest.mark.decision(72)
def test_heralded_decoder_corrects_every_pattern_of_up_to_d_minus_1_erasures_at_d3():
    r = check_patterns("gen3", 2e-3, 3, 1.0, exhaustive=2, samples=0)
    assert r["by_size"][1]["wrong"] == 0 and r["by_size"][2]["wrong"] == 0
    assert r["by_size"][2]["patterns"] > 100_000


def _decode_patterns(dec, dem, pats):
    n_det, n_obs = dem.num_detectors, dem.num_observables
    dets = np.zeros((len(pats), n_det), dtype=np.uint8)
    obs = np.zeros((len(pats), n_obs), dtype=np.uint8)
    for i, pat in enumerate(pats):
        ds, os_ = set(), set()
        for dd, oo in pat:
            ds ^= dd
            os_ ^= oo
        dets[i, list(ds)] = 1
        obs[i, list(os_)] = 1
    out = dec.decode_shots_bit_packed(bit_packed_detection_event_data=np.packbits(dets, axis=1, bitorder="little"))
    return int(np.any(np.unpackbits(out, axis=1, bitorder="little")[:, :n_obs] != obs, axis=1).sum())


@pytest.mark.decision(72)
def test_the_erasure_check_is_not_vacuous():
    """d erasures can make a logical error, and matching that ignores the heralds fails some pairs at d = 3."""
    c = _erasure_circuit(3, "X")
    dem = c.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    hf = herald_faults(dem)
    rng = random.Random(3)
    hs = sorted(hf)
    triples = [tuple(rng.choice(hf[h]) for h in rng.sample(hs, 3)) for _ in range(20000)]
    assert _decode_patterns(CorrelatedMatching().compile_decoder_for_dem(dem=dem), dem, triples) > 0
    pairs = [tuple(rng.choice(hf[h]) for h in rng.sample(hs, 2)) for _ in range(20000)]
    blind = pymatching.Matching.from_detector_error_model(dem)

    class _Blind:
        def decode_shots_bit_packed(self, *, bit_packed_detection_event_data):
            return blind.decode_batch(bit_packed_detection_event_data, bit_packed_shots=True, bit_packed_predictions=True)
    assert _decode_patterns(_Blind(), dem, pairs) > 0


@pytest.mark.decision(72)
def test_exact_weight_zero_reference_also_corrects_erasure_pairs_at_d3():
    c = _erasure_circuit(3, "Z")
    dem = c.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    hf = herald_faults(dem)
    rng = random.Random(5)
    hs = sorted(hf)
    pairs = [tuple(rng.choice(hf[h]) for h in rng.sample(hs, 2)) for _ in range(500)]
    assert _decode_patterns(HeraldedExact().compile_decoder_for_dem(dem=dem), dem, pairs) == 0


@pytest.mark.decision(72)
def test_without_erasures_heralded_is_correlated_matching_on_the_plain_circuit():
    c = memory_circuit(3, 3, "X", noise.uniform(2e-3))
    assert "HERALDED_ERASE" not in str(c)
    t = task(c, lenient=True)
    dem = t.detector_error_model
    dets = c.compile_detector_sampler(seed=2).sample(2000)
    packed = np.packbits(dets, axis=1, bitorder="little")
    a = CorrelatedMatching().compile_decoder_for_dem(dem=dem).decode_shots_bit_packed(bit_packed_detection_event_data=packed)
    from sims.sample import custom_decoders
    b = custom_decoders()["heralded"].compile_decoder_for_dem(dem=dem).decode_shots_bit_packed(bit_packed_detection_event_data=packed)
    assert np.array_equal(a, b)
