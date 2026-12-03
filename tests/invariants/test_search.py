"""L3, search for counterexamples: random small circuits and settings, each traced schedule audited.

`hypothesis` draws circuits (1-6 qubits, up to 30 gates of H, S, S†, T, T†, X, CNOT, CZ, and mid-circuit
measurement with reuse) and settings (generation, distance, factories, a scheduler variant, T2 and zone
size perturbed), schedules them with a trace and requires: the independent audit passes (tests/audit.py),
runtime is at least its lower bound, and the error terms are finite and non-negative. A failure is shrunk
to a minimal example. The default run tries a few dozen cases; `pytest -m slow` tries 600."""

import math
import warnings
from dataclasses import replace

import pytest
from hypothesis import HealthCheck, event, given, settings
from hypothesis import strategies as st

from audit import Audit, Physics
from conftest import ROOT
from helpers import schedule_once
from ion_estimator.circuit import Circuit
from ion_estimator.config import hardware_path, load_hardware, load_model
from ion_estimator.hardware import HardwareModel
from ion_estimator.intervals import IntervalCurve, IntervalTable
from ion_estimator.lowering import lower
from ion_estimator.scheduler import schedule
from ion_estimator.tiled import schedule_tiled

ONE = ["h", "s", "sdg", "t", "tdg", "x"]
TWO = ["cx", "cz"]
TABLE = IntervalTable("search", "interval_search.yaml",
                      {d: IntervalCurve(0.01, (0.0, 2e-3, 1e-2, 5e-2, 0.3), (1.0, 1.1, 1.6, 4.0, 40.0)) for d in (3, 5)})
VARIANTS = {"flat": (schedule, "default", {}), "flat tuned": (schedule, "default", {"round_interval": "tuned",
                                                                                  "interval_table": TABLE}),
            "tiled": (schedule_tiled, "tiled", {}),
            "tiled tuned": (schedule_tiled, "tiled", {"round_interval": "tuned", "interval_table": TABLE}),
            "random draws": (schedule, "random", {})}


@st.composite
def circuits(draw):
    n = draw(st.integers(1, 6))
    c = Circuit("drawn", n)
    for _ in range(draw(st.integers(0, 30))):
        kind = draw(st.sampled_from(["one", "two", "measure"] if n > 1 else ["one", "measure"]))
        if kind == "one":
            c.add(draw(st.sampled_from(ONE)), draw(st.integers(0, n - 1)))
        elif kind == "two":
            a, b = draw(st.lists(st.integers(0, n - 1), min_size=2, max_size=2, unique=True))
            c.add(draw(st.sampled_from(TWO)), a, b)
        else:
            q = draw(st.integers(0, n - 1))
            c.add("measure", q).add("reset", q)
    return c


cases = st.fixed_dictionaries({
    "circuit": circuits(), "gen": st.sampled_from([3, 4, 5, 6]), "d": st.sampled_from([3, 5]),
    "F_T": st.integers(1, 3), "F_Y": st.integers(1, 2), "variant": st.sampled_from(sorted(VARIANTS)),
    "T2": st.sampled_from([0.1, 1.0, 10.0]), "S": st.sampled_from([1.0, 1.5, 4.0]), "G": st.sampled_from([1, 2, 4]),
})


def check(case):
    fn, mname, mkw = VARIANTS[case["variant"]]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = replace(load_model(ROOT / f"configs/model/{mname}.yaml"), **mkw)
        cfg = (load_hardware(hardware_path(f"gen{case['gen']}"), G=case["G"]) if fn is schedule_tiled
               else load_hardware(hardware_path(f"gen{case['gen']}")))
        hw = HardwareModel.from_config(cfg)
        hw = replace(hw, T2=hw.T2 * case["T2"], S=hw.S * case["S"])
        lc = lower(case["circuit"], model.error_budget / 3, model.rotation_synthesis, model.measure_all_at_end)
        d = case["d"]
        r = schedule_once(fn, lc, hw, model, d, case["F_T"], case["F_Y"], record_trace=True)
    event("audited" if r.feasible else f"rejected: {r.reason.split(':')[0]}")
    if not r.feasible:
        return
    tuned = model.round_interval == "tuned"
    ph = Physics(S=hw.S, p_2q=hw.p_2q, T2=hw.T2, A=hw.A, p_th=hw.p_th, alpha_th=model.alpha_th, k=model.k,
                 tuned=tuned, tau=TABLE.curves[d].tau_star if tuned else 0.0, refresh=model.round_interval_refresh,
                 waits=TABLE.curves[d].waits if tuned else None, ratios=TABLE.curves[d].ratios if tuned else None,
                 tiled=fn is schedule_tiled)
    problems = Audit(lc, ph, d, r).violations()
    assert not problems, "\n".join(problems[:10])
    assert r.runtime >= r.lower_bound["bound"] * (1 - 1e-9)
    for x in (r.P_mem, r.P_T, r.P_Y, r.P_mem_idle):
        assert math.isfinite(x) and x >= -1e-15


@settings(max_examples=40, deadline=None, suppress_health_check=[HealthCheck.too_slow])
@given(cases)
def test_drawn_cases_pass_the_audit(case):
    check(case)


@pytest.mark.slow
@settings(max_examples=600, deadline=None, suppress_health_check=[HealthCheck.too_slow])
@given(cases)
def test_drawn_cases_pass_the_audit_long(case):
    check(case)
