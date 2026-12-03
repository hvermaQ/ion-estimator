"""L1: qec.py, the patch, its round and the logical error formula."""

import math
import pytest
from conftest import with_hw
from ion_estimator.qec import (
    ions_per_patch, p_logical, p_th_eff, round_gate_count, round_schedule, stabilizers,
)


@pytest.mark.parametrize("d", [3, 5, 7, 9, 11])
def test_stabilizer_count(d):
    assert len(stabilizers(d)) == d * d - 1


@pytest.mark.parametrize("d", [3, 5, 7, 9, 11])
def test_round_gate_count_and_depth(d):
    # Regression pin from the design log: 4d(d-1) two-qubit gates, DAG depth 4, no data qubit reused
    # within a layer (round_schedule raises if it would be).
    assert round_gate_count(d) == 4 * d * (d - 1)
    assert len(round_schedule(d)) == 4


def test_patch_size():
    assert [ions_per_patch(d) for d in (3, 5, 7)] == [17, 49, 97]


def test_threshold_penalty():
    assert p_th_eff(0.01, 1 / 6, 1) == pytest.approx(0.01 / (7 / 6))
    assert p_th_eff(0.01, 1 / 6, 0) == 0.01


def test_logical_error_formula():
    # Fowler et al.: 0.03 (100 p)^((d+1)/2)
    assert p_logical(1e-3, 3, 0.03, 0.01) == pytest.approx(0.03 * 0.1 ** 2)


# --- structure of the rotated code (added 2026-11-23: mutation testing found only the count checked) -----

def _support(s):
    return {q for q in s.data if q is not None}


@pytest.mark.parametrize("d", [2, 3, 5, 7])
def test_stabilizers_have_the_rotated_codes_structure(d):
    from ion_estimator.qec import data_qubits
    st = stabilizers(d)
    assert data_qubits(d) == d * d
    xs, zs = [s for s in st if s.kind == "X"], [s for s in st if s.kind == "Z"]
    if d % 2:
        assert len(xs) == len(zs) == (d * d - 1) // 2                       # odd d: as many X as Z checks
    else:
        assert (len(xs), len(zs)) == (d * d // 2 - 1, d * d // 2)           # even d: one Z check more
    weights = sorted(len(_support(s)) for s in st)
    assert set(weights) <= {2, 4} and weights.count(2) == 2 * (d - 1)
    assert len({s.plaquette for s in st}) == len(st)                          # one stabilizer per plaquette
    assert all(0 <= i <= d and 0 <= j <= d for s in st for i, j in [s.plaquette])
    assert all(0 <= a < d and 0 <= b < d for s in st for a, b in _support(s))
    assert set().union(*(_support(s) for s in st)) == {(a, b) for a in range(d) for b in range(d)}
    assert all(len(_support(x) & _support(z)) % 2 == 0 for x in xs for z in zs)   # X and Z checks commute
    for s in st:
        i, j = s.plaquette
        assert s.kind == ("X" if (i + j) % 2 == 0 else "Z")                  # checkerboard
        if len(_support(s)) == 2:                                             # boundaries: X top/bottom, Z left/right
            assert (s.kind == "X" and i in (0, d)) or (s.kind == "Z" and j in (0, d))
        else:
            assert 1 <= i <= d - 1 and 1 <= j <= d - 1


def test_distance_below_two_is_refused():
    assert len(stabilizers(2)) == 3
    with pytest.raises(ValueError, match=r"^distance must be at least 2$"):
        stabilizers(1)
