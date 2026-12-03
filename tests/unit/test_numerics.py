"""L1, numerical edges: compensated sums, capped and monotone formulas, determinism, writers that never overwrite."""

import json
import math
import warnings
from dataclasses import replace

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

from conftest import ROOT
from ion_estimator.config import hardware_path, load_hardware, load_model
from ion_estimator.erasure import erasure_factor, poisson_quantile
from ion_estimator.factories import patch_error
from ion_estimator.intervals import IntervalCurve
from ion_estimator.library import build
from ion_estimator.qec import p_logical
from ion_estimator.report import to_json
from ion_estimator.scheduler import RunningSum
from ion_estimator.solver import estimate

floats = st.floats(min_value=-1e12, max_value=1e12, allow_nan=False, allow_infinity=False)


@settings(max_examples=300, deadline=None)
@given(st.lists(st.one_of(floats, st.floats(min_value=-1e-300, max_value=1e-300), st.integers(-10**6, 10**6)),
                max_size=200))
@example([8, 0.00042249441391907174, 0.00042249441391907174])   # leading int: the first float is added plainly
def test_running_sum_equals_the_builtin_sum_bit_for_bit(xs):
    rs = RunningSum()
    for x in xs:
        rs.add(x)
    assert rs.total() == sum(xs) or (not xs and rs.total() == 0.0)
    if xs:
        assert rs.peak == max(xs) and rs.n == len(xs)


def test_running_sum_keeps_many_tiny_terms():
    rs = RunningSum()
    rs.add(1.0)
    for _ in range(10_000):
        rs.add(1e-17)
    assert rs.total() == pytest.approx(1.0 + 1e-13, rel=1e-15)


@given(st.floats(min_value=0, max_value=1), st.sampled_from([3, 5, 7, 9, 15, 25]))
def test_logical_error_is_capped_at_one_half_and_monotone(p, d):
    A, pth = 0.03, 0.01
    a, b = p_logical(p, d, A, pth), p_logical(min(1.0, p * 1.1 + 1e-12), d, A, pth)
    assert 0 <= a <= 0.5 and b >= a


@given(st.floats(min_value=1e-6, max_value=0.05), st.sampled_from([-3, -5, 3, 5]))
def test_patch_error_is_never_negative(pe, dist):
    assert patch_error(max(pe, 1e-4), dist, 0.03, 0.01, 1e-4) >= 0


@given(st.floats(min_value=0, max_value=5), st.floats(min_value=0, max_value=5), st.sampled_from([3, 5, 9]))
def test_erasure_factor_is_at_least_one_and_monotone(x1, x2, d):
    lo, hi = sorted((x1, x2))
    f_lo, f_hi = erasure_factor(lo * 1e-4, 1e-4, d), erasure_factor(hi * 1e-4, 1e-4, d)
    assert 1.0 <= f_lo <= f_hi * (1 + 1e-12)


@given(st.floats(min_value=0, max_value=5e3), st.floats(min_value=0, max_value=5e3))
def test_reservoir_grows_with_the_expected_losses(m1, m2):
    lo, hi = sorted((m1, m2))
    assert poisson_quantile(lo) <= poisson_quantile(hi)


@given(st.lists(st.floats(min_value=0.5, max_value=50), min_size=2, max_size=8), st.floats(min_value=0, max_value=10))
def test_interval_ratio_never_below_one_and_monotone_on_a_rising_table(raw, g):
    rs = sorted(raw)
    waits = tuple(float(i) for i in range(len(rs)))
    c = IntervalCurve(1.0, waits, tuple(rs))
    r1, _ = c.ratio(g)
    r2, _ = c.ratio(g + 0.25)
    assert r1 >= 1.0 and r2 >= r1 - 1e-12


def test_an_estimate_is_deterministic(tmp_path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = replace(load_model(ROOT / "configs/model/roadmap.yaml"), scan_d=(3, 5), scan_F_T=(1, 2), scan_F_Y=(1,),
                    scan_tiles=(1, 4), scan_factory_tiles=(1,))
        cfg = load_hardware(hardware_path("gen3"))
        a, b = tmp_path / "a.json", tmp_path / "b.json"
        to_json(estimate(build("cuccaro_adder", n=2), cfg, m), a)
        to_json(estimate(build("cuccaro_adder", n=2), cfg, m), b)
    assert json.loads(a.read_text()) == json.loads(b.read_text())


def test_compare_runs_never_overwrites_an_earlier_comparison(tmp_path):
    import compare_runs
    for name in ("one", "two"):
        d = tmp_path / name / "frontier" / "toffoli"
        d.mkdir(parents=True)
        (d / "gen3.json").write_text(json.dumps({"circuit": "toffoli", "hardware": "gen3", "generation": 3,
                                                 "points": {"accepted": 1},
                                                 "frontier": [{"d": 3, "physical_qubits": 10, "runtime": 1.0}]}))
    for _ in range(2):
        assert compare_runs.main(["x", str(tmp_path / "one"), str(tmp_path / "two")]) == 0
    files = sorted(p.name for p in (tmp_path / "one" / "summary").glob("compare_two*.md"))
    assert files == ["compare_two.md", "compare_two_2.md"]
