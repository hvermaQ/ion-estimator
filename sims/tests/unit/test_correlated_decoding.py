"""L1 (sims), v1.9: correlated matching and what it is given (design decision 74).

Correlated matching is for one patch (the Y state); across a transversal CNOT it loses distance (74d), so
it refuses several patches, and the CNOT keeps ordered matching with BP-OSD as the comparison. Stim's splits
are made usable for PyMatching without changing any fault. Fit files are new files.
"""

import numpy as np
import pytest
import stim

from sims.cnot import cnot_circuit
from sims.decoders import (Bp, CorrelatedMatching, _faults, clean_for_matching, is_split, patch_count,
                           unsplit_faults, whole_faults)
from sims.experiments import cnot as cnot_exp
from sims.experiments.memory import make_noise, write_fit
from sims.memory import memory_circuit
from sims.sample import custom_decoders

pytestmark = pytest.mark.decision(74)


def _noise(kind="gen3", p=2e-3):
    return make_noise(kind, p)[0]


def _same_faults(a, b):
    x = {(dets, obs): p for p, dets, obs in _faults(a)}
    y = {(dets, obs): p for p, dets, obs in _faults(b)}
    return set(x) == set(y) and all(abs(x[k] / y[k] - 1) < 1e-9 for k in y)


def test_whole_faults_undoes_stims_split():
    c = cnot_circuit(3, 3, "Z", _noise())
    split = c.detector_error_model(decompose_errors=True)
    assert is_split(split) and not is_split(c.detector_error_model())
    assert _same_faults(whole_faults(split), c.detector_error_model())
    assert whole_faults(split).num_detectors == c.num_detectors


@pytest.mark.parametrize("d", [5, 7])
def test_stim_leaves_faults_of_three_checks_unsplit_across_a_cnot(d):
    """The finding behind 74d: a measurement error on A before the CNOT fires two checks of A and one of B."""
    c = cnot_circuit(d, d, "Z", _noise())
    n, total = unsplit_faults(c.detector_error_model(decompose_errors=True, ignore_decomposition_failures=True))
    assert n > 100 and total > 0.1


def test_cleaning_folds_lone_observables_and_changes_no_fault():
    dem = stim.DetectorErrorModel("error(0.01) D0 D1 ^ D2 L0 ^ L0\nerror(0.02) D3 ^ L0\nerror(0.03) L0\nerror(0.04) D4")
    clean = clean_for_matching(dem)
    assert str(clean) == "error(0.01) D0 D1 L0 ^ D2 L0\nerror(0.02) D3 L0\nerror(0.04) D4"   # L0 L0: none in all
    c = cnot_circuit(3, 3, "Z", _noise())
    split = c.detector_error_model(decompose_errors=True)
    detected = stim.DetectorErrorModel()
    for inst in whole_faults(split).flattened():
        if inst.type != "error" or any(t.is_relative_detector_id() for t in inst.targets_copy()):
            detected.append(inst)
    assert _same_faults(whole_faults(clean_for_matching(split)), detected)


def test_correlated_matching_refuses_several_patches():
    assert patch_count(cnot_circuit(3, 2, "Z", _noise()).detector_error_model()) == 2
    assert patch_count(memory_circuit(3, 3, "Z", _noise()).detector_error_model()) == 1
    with pytest.raises(ValueError, match="74d"):
        CorrelatedMatching().compile_decoder_for_dem(dem=cnot_circuit(3, 2, "Z", _noise()).detector_error_model(
            decompose_errors=True))
    assert isinstance(custom_decoders()["correlated"], CorrelatedMatching)


def test_correlated_matching_decodes_one_patch():
    c = memory_circuit(3, 3, "Z", _noise())
    dec = CorrelatedMatching().compile_decoder_for_dem(dem=c.detector_error_model(decompose_errors=True))
    zero = np.zeros((4, (c.num_detectors + 7) // 8), dtype=np.uint8)
    assert not dec.decode_shots_bit_packed(bit_packed_detection_event_data=zero).any()


def test_the_cnot_experiment_offers_ordered_matching_and_belief_propagation_only():
    with pytest.raises(SystemExit):
        cnot_exp.main(["--decoders", "correlated"])
    t = next(cnot_exp.tasks("gen3", [2e-3], [3]))
    assert t.detector_error_model == t.circuit.detector_error_model()       # stored counts still resume


def test_belief_propagation_reads_a_split_model_whole():
    c = cnot_circuit(3, 2, "Z", _noise())
    split = c.detector_error_model(decompose_errors=True)
    dec = Bp("osd").compile_decoder_for_dem(dem=split)
    ref = Bp("osd").compile_decoder_for_dem(dem=c.detector_error_model())
    assert dec.observables.shape == ref.observables.shape            # the same faults, one column each
    fs = [f for f in _faults(c.detector_error_model()) if f[1]][:200]
    syn = np.zeros((len(fs), c.num_detectors), dtype=np.uint8)
    for i, (_, dets, _) in enumerate(fs):
        syn[i, list(dets)] = 1
    packed = np.packbits(syn, axis=1, bitorder="little")
    a = dec.decode_shots_bit_packed(bit_packed_detection_event_data=packed)
    b = ref.decode_shots_bit_packed(bit_packed_detection_event_data=packed)
    assert (a == b).all()


def test_stamped_fit_files_never_replace_one(tmp_path):
    out = {"experiment": "x", "decoders": {"bposd": {"alpha_th": {"value": 0.2}}}}
    (tmp_path / "cnot_gen3.yaml").write_text("decoders: {ordered: {}}\n")
    a = write_fit(out, "cnot_gen3", tmp_path, stamp=True)
    b = write_fit(out, "cnot_gen3", tmp_path, stamp=True)
    assert a != b and a.exists() and b.exists()
    assert (tmp_path / "cnot_gen3.yaml").read_text() == "decoders: {ordered: {}}\n"
    assert a.name.startswith("cnot_gen3_") and len(a.stem) >= len("cnot_gen3_20261124_100000")
