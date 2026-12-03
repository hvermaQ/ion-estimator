"""L2 (sims): magic-state injection circuits."""

import warnings
import numpy as np
import pytest
from sims import noise
from sims.experiments.injection import summarise
from sims.injection import corner_injection_circuit, start_basis
from sims.sample import collect, task


def test_start_state_reduces_the_logical_operators_to_the_corner():
    d = 5
    assert all(start_basis(0, j) == "Z" for j in range(1, d))        # rest of row 0 (logical Z) in |0>
    assert all(start_basis(i, 0) == "X" for i in range(1, d))        # rest of column 0 (logical X) in |+>


@pytest.mark.parametrize("basis", ["Z", "X"])
@pytest.mark.parametrize("d", [3, 5])
def test_injected_value_survives_without_noise(basis, d):
    c, mask = corner_injection_circuit(d, basis, noise.uniform(0))
    det, obs = c.compile_detector_sampler(seed=1).sample(200, separate_observables=True)
    assert not det.any() and not obs.any()
    assert len(np.unpackbits(mask, bitorder="little")) >= c.num_detectors


def test_the_corner_is_unprotected_and_checked_rounds_are_selected():
    c, mask = corner_injection_circuit(3, "Z", noise.uniform(1e-3), checked_rounds=2, rounds_after=2)
    assert len(c.shortest_graphlike_error()) == 1                    # one fault on the corner is a logical error
    sel = np.unpackbits(mask, bitorder="little")[:c.num_detectors]
    # round 0: only the checks fixed by the start state and away from the corner; round 1: all 8
    assert sel.sum() == 3 + 8 and sel[:11].all() and not sel[11:].any()


def test_post_selection_lowers_the_error_and_discards_attempts():
    nz = noise.uniform(2e-3)
    rows = []
    for cr in (1, 2):
        c, mask = corner_injection_circuit(3, "Z", nz, cr)
        c2, mask2 = corner_injection_circuit(3, "X", nz, cr)
        rows += collect([task(c, postselect=mask, protocol="corner", p=2e-3, d=3, checked_rounds=cr, basis="Z"),
                         task(c2, postselect=mask2, protocol="corner", p=2e-3, d=3, checked_rounds=cr, basis="X")],
                        ["pymatching"], max_shots=100_000, max_errors=100_000, workers=2)
    one, two = summarise(rows)
    assert (one["checked_rounds"], two["checked_rounds"]) == (1, 2)
    assert two["c_inj"] < 0.7 * one["c_inj"] and two["discard"] > one["discard"] > 0
    assert 0.5 < two["c_inj"] < 10                                   # a few times the gate error
