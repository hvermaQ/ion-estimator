"""L5 (sims, opt-in): published circuits (Gidney et al. cultivation, Li injection) under our noise."""

import warnings
import numpy as np
import pytest
import stim
from sims import noise, published
from sims.decoders import NoCorrection
from sims.experiments.cultivation import fit_cubic, source
from sims.experiments.ystate import summarise
from sims.renoise import renoise

def _counts(c):
    out = {}
    for i in c.flattened():
        if i.name in ("DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Z_ERROR"):
            out[i.name, round(i.gate_args_copy()[0], 12)] = out.get((i.name, round(i.gate_args_copy()[0], 12)), 0) + len(i.targets_copy())
    return out

have = pytest.mark.skipif(not (published.EXTERNAL / "cultivation" / "circuits").exists()
                          or not (published.EXTERNAL / "inplace_y" / "circuits").exists()
                          or not (published.EXTERNAL / "hook_injection" / "circuits").exists(),
                          reason="published circuits not downloaded (sims.published.fetch)")


def test_renoise_reproduces_stims_own_uniform_noise():
    p = 2e-3
    ref = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=4, after_clifford_depolarization=p,
                                 before_measure_flip_probability=p, after_reset_flip_probability=p)
    ours = renoise(ref, noise.uniform(p))
    assert _counts(ours) == _counts(ref)
    assert ours.detector_error_model().flattened().approx_equals(ref.detector_error_model().flattened(), atol=1e-12)


def test_renoise_applies_our_model():
    nz = noise.generation(0)
    c = stim.Circuit("R 0 1\nTICK\nH 0\nTICK\nCX 0 1\nTICK\nM 1\nDETECTOR rec[-1]\nTICK\nCX rec[-1] 0\nMPP X0*X1")
    out = str(renoise(c, nz))
    assert f"DEPOLARIZE2({nz.p_2q:g}) 0 1" in out and f"DEPOLARIZE1({nz.p_1q:g}) 0" in out
    assert out.count("X_ERROR") == 2                              # one after the reset, one before the measurement
    assert "CX rec[-1] 0" in out and out.count("DEPOLARIZE2") == 1   # the classical correction adds no error
    z = [i for i in renoise(c, nz).flattened() if i.name == "Z_ERROR"]
    assert [round(i.gate_args_copy()[0], 12) for i in z][1] == pytest.approx(nz.idle(nz.t_layer))   # the CX layer
    assert z[-1].gate_args_copy()[0] == pytest.approx(nz.idle(nz.t_cool + nz.t_measure + nz.t_reset))  # qubit 0 waits out the readout
    wait = [i for i in renoise(c, nz, t_wait=0.01).flattened() if i.name == "Z_ERROR"][-1].gate_args_copy()[0]
    assert wait == pytest.approx(nz.idle(nz.t_cool + nz.t_measure + nz.t_reset + 0.01))


def test_no_correction_decoder_and_cubic_fit():
    dec = NoCorrection().compile_decoder_for_dem(dem=stim.DetectorErrorModel("error(0.1) D0 L0"))
    assert not dec.decode_shots_bit_packed(bit_packed_detection_event_data=np.ones((5, 1), dtype=np.uint8)).any()
    C, rel = fit_cubic([(5e-3, 25, 2_000_000), (7e-3, 69, 2_000_000)])     # errors = 100 * kept * p^3
    assert C == pytest.approx(100, rel=0.05) and rel == pytest.approx(1 / 94 ** 0.5)
    assert fit_cubic([(5e-3, 0, 10)]) is None


def test_y_summary_counts_rounds_of_memory():
    rows = [dict(p=1e-3, d=5, b=b, rb=0, shots=10 ** 6, errors=e) for b, e in (("Z", 500), ("X", 500), ("Y", 1500))]
    (q,) = summarise(rows)
    assert q["excess"] == pytest.approx(1e-3) and q["assumed_rounds"] == 4
    assert q["rounds_equivalent"] == pytest.approx(1e-3 / 2 / (5e-4 / 5))          # 5 rounds per operation


@have
def test_published_circuits_stay_fixed_under_our_noise_model():
    nz0 = noise.uniform(0)
    for c in (source("unitary"), source("bell"),
              published.load("inplace_y", p="0.001", d=3, r=3, b="Y", rb=0),
              published.load("hook_injection", p="0.001", b="hook_inject_Y_magic_verify", post_r=2, post_d=3)):
        quiet = renoise(c, nz0)
        det, obs = quiet.compile_detector_sampler(seed=1).sample(50, separate_observables=True)
        assert not det.any() and not obs.any()
        renoise(c, noise.generation(0, 3)).detector_error_model()                  # every check still fixed


@have
def test_hook_record_marks_its_post_selected_checks():
    c = published.load("hook_injection", p="0.001", b="li_inject_Y_magic_verify", post_r=2, post_d=3)
    sel = np.unpackbits(published.postselection_mask(c, published.hook_flag), bitorder="little")[:c.num_detectors]
    assert 0 < sel.sum() < 0.05 * c.num_detectors
    assert np.unpackbits(published.postselection_mask(c), bitorder="little")[:c.num_detectors].all()
    with pytest.raises(LookupError):
        published.find("hook_injection", p="0.001", b="hook_inject_Y_magic_verify")   # several match


@have
def test_cultivation_discards_less_under_our_noise_than_under_the_published_one():
    src = source("unitary")                                       # published: uniform noise, p = 1e-3, idle errors included
    def discard(c):
        det = c.compile_detector_sampler(seed=1).sample(200_000)
        return float(det.any(axis=1).mean())
    ours = discard(renoise(src, noise.generation(0, 1e-3 / 7.9e-4)))   # the same two-qubit error, our single-qubit and idle errors
    assert 0.05 < ours < discard(src) < 0.5
