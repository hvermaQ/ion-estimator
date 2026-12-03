"""L2 (sims): T gadget, chains and fan-outs of patches."""

import warnings
import numpy as np
import pytest
from sims import noise
from sims.cnot import cnot_circuit
from sims.decoders import OrderedMatching, _faults
from sims.experiments.tgadget import k_needed
from sims.gadgets import LINKS, chain_circuit, t_gadget_circuit
from sims.multi import Sim

def _wrong(circuit, fault_sets, links=None):
    """How many of the given sets of faults the ordered decoder gets wrong."""
    dem = circuit.detector_error_model()
    faults = list(_faults(dem))
    sets = fault_sets(len(faults))
    syn = np.zeros((len(sets), dem.num_detectors), dtype=np.uint8)
    obs = np.zeros((len(sets), dem.num_observables), dtype=np.uint8)
    for n, ks in enumerate(sets):
        for k in ks:
            _, dets, o = faults[k]
            syn[n, list(dets)] ^= 1
            obs[n, list(o)] ^= 1
    dec = OrderedMatching(links).compile_decoder_for_dem(dem=dem)
    out = dec.decode_shots_bit_packed(bit_packed_detection_event_data=np.packbits(syn, axis=1, bitorder="little"))
    return int((np.unpackbits(out, axis=1, bitorder="little")[:, :dem.num_observables] != obs).any(axis=1).sum())

def _singles(n):
    return [[k] for k in range(n)]

def _quiet_run(circuit):
    det, obs = circuit.compile_detector_sampler(seed=1).sample(100, separate_observables=True)
    return not det.any() and not obs.any()


@pytest.mark.parametrize("basis", ["Z", "X"])
def test_builder_reproduces_the_two_patch_cnot_experiment(basis):
    nz = noise.uniform(1e-3)
    s = Sim(3, nz)
    s.add_patch("A", basis)
    s.add_patch("B", basis)
    s.round(["A", "B"])
    for _ in range(3):
        s.wait(["A", "B"])
        s.cnot("A", "B")
        s.round(["A", "B"], wait=False)
    s.measure_out("A", basis)
    s.measure_out("B", basis)
    assert s.circuit.detector_error_model().approx_equals(cnot_circuit(3, 3, basis, nz).detector_error_model(), atol=1e-12)


def test_cnots_must_go_from_earlier_to_later_patches():
    s = Sim(3, noise.uniform(0))
    s.add_patch("A")
    s.add_patch("B")
    with pytest.raises(ValueError):
        s.cnot("B", "A")


@pytest.mark.parametrize("k", [0, 1, 3])
def test_t_gadget_value_is_fixed_and_single_faults_are_corrected(k):
    assert _quiet_run(t_gadget_circuit(3, k, noise.uniform(0)))
    c = t_gadget_circuit(3, k, noise.generation(0, 2))
    assert c.num_observables == 1 and _wrong(c, _singles) == 0


def test_t_gadget_data_patch_is_not_read_out():
    c = t_gadget_circuit(3, 3, noise.uniform(1e-3))
    n_data_readouts = sum(1 for i in c.flattened() if i.name == "M" and len(i.targets_copy()) == 9)
    assert n_data_readouts == 1                                   # the helper only: the decoder decides before D ends


@pytest.mark.parametrize("pattern", ["line", "fanout"])
@pytest.mark.parametrize("basis", ["Z", "X"])
def test_chains_are_fixed_without_noise_and_decoded_together_correct_single_faults(pattern, basis):
    assert _quiet_run(chain_circuit(3, 3, basis, noise.uniform(0), pattern))
    c = chain_circuit(3, 3, basis, noise.uniform(1e-3), pattern)
    assert c.num_observables == 3 and _wrong(c, _singles) == 0


def test_a_line_cannot_be_decoded_in_pairs_but_a_fanout_can():
    line, fan = (chain_circuit(3, 3, "Z", noise.uniform(1e-3), p) for p in ("line", "fanout"))
    assert _wrong(line, _singles, LINKS["line"]) > 50            # an error on A reaches C within one step
    assert _wrong(fan, _singles, LINKS["fanout"]) == 0


def test_fanout_corrects_pairs_of_faults_at_distance_5():
    c = chain_circuit(5, 2, "Z", noise.uniform(1e-3), "fanout")
    rng = np.random.default_rng(0)
    assert _wrong(c, lambda n: rng.integers(0, n, size=(8000, 2)).tolist()) == 0
