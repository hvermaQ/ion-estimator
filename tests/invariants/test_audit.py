"""L3: every traced schedule passes the independent audit (tests/audit.py): zone capacity, one round and one
operation per patch per sweep, every operation once and in order, decoder windows, the clock rule of the
tuned interval, timing, supply counts, and P_mem recomputed from the trace."""

import warnings
from dataclasses import replace

import pytest

from audit import Audit, Physics
from conftest import ROOT
from helpers import lowered, schedule_once
from ion_estimator.config import hardware_path, load_hardware, load_model
from ion_estimator.hardware import HardwareModel
from ion_estimator.intervals import IntervalCurve, IntervalTable, assumed_tau_star
from ion_estimator.scheduler import schedule
from ion_estimator.tiled import schedule_tiled

CIRCUITS = [("toffoli", {}), ("cuccaro_adder", {"n": 3}), ("qft", {"n": 4}), ("ghz", {"n": 6}),
            ("parallel_t", {"n": 4, "layers": 3}), ("random_clifford_t", {"n": 5, "depth": 15}),
            ("t_ladder", {"n_t": 10}), ("mcx", {"n_controls": 4})]
WAITS = (0.0, 1e-3, 5e-3, 2e-2, 1e-1, 0.5)
RATIOS = (1.0, 0.98, 1.3, 2.5, 9.0, 60.0)
TABLE = IntervalTable("test", "interval_test.yaml", {d: IntervalCurve(0.012, WAITS, RATIOS) for d in (3, 5, 7)})

# variant -> (scheduler, model file, model changes, hardware changes)
VARIANTS = {
    "flat": (schedule, "default", {}, {}),
    "flat tuned assumed": (schedule, "default", {"round_interval": "tuned"}, {}),
    "flat tuned simulated": (schedule, "default", {"round_interval": "tuned", "interval_table": TABLE}, {}),
    "flat tuned, no refresh": (schedule, "default", {"round_interval": "tuned", "interval_table": TABLE,
                                                     "round_interval_refresh": False}, {}),
    "flat erasures": (schedule, "default", {}, {"p_erase": "half"}),
    "flat random draws": (schedule, "random", {}, {}),
    "tiled": (schedule_tiled, "tiled", {}, {}),
    "tiled tuned simulated": (schedule_tiled, "tiled", {"round_interval": "tuned", "interval_table": TABLE}, {}),
    "tiled factory tiles": (schedule_tiled, "tiled_factory_tiles", {}, {}),
}


def physics(hw, model, d, tiled: bool) -> Physics:
    """The audit's numbers, written out here: the erasure factor and tau* by their own formulas."""
    x = hw.p_erase / hw.p_2q
    A = hw.A * (1 + x) ** ((d + 1) / 2)
    tuned = model.round_interval == "tuned"
    table = model.interval_table
    if tuned and table is not None:
        tau = table.curves[d].tau_star or 0.0
    elif tuned:
        k = (d + 1) / 2
        tau = max(0.0, (hw.T2 * hw.p_2q - k * hw.gate_time()) / (k - 1))
        assert (assumed_tau_star(hw.T2, hw.p_2q, d, hw.gate_time()) or 0.0) == pytest.approx(tau)
    else:
        tau = 0.0
    return Physics(S=hw.S, p_2q=hw.p_2q, T2=hw.T2, A=A, p_th=hw.p_th, alpha_th=model.alpha_th, k=model.k,
                   tuned=tuned, tau=tau, refresh=model.round_interval_refresh,
                   waits=table.curves[d].waits if (tuned and table) else None,
                   ratios=table.curves[d].ratios if (tuned and table) else None, tiled=tiled)


@pytest.mark.decision("10-14", 35, 71)
@pytest.mark.parametrize("variant", list(VARIANTS))
@pytest.mark.parametrize("gen", [3, 5])
def test_traced_schedules_pass_the_audit(variant, gen):
    fn, mname, mkw, hkw = VARIANTS[variant]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = replace(load_model(ROOT / f"configs/model/{mname}.yaml"), **mkw)
        cfg = load_hardware(hardware_path(f"gen{gen}"), G=4) if fn is schedule_tiled else load_hardware(hardware_path(f"gen{gen}"))
        hw = HardwareModel.from_config(cfg)
        if hkw.get("p_erase") == "half":
            hw = replace(hw, p_erase=0.5 * hw.p_2q)
        ft = 1 if model.helper_placement == "factory_tiles" else 0
        audited = 0
        problems = []
        for name, kw in CIRCUITS:
            lc = lowered(name, kw, model)
            for d, F_T, F_Y in ((3, 2, 1), (5, 1, 1)):
                extra = {"factory_tiles": ft} if fn is schedule_tiled else {}
                r = schedule_once(fn, lc, hw, model, d, F_T, F_Y, record_trace=True, **extra)
                if not r.feasible:
                    continue
                audited += 1
                problems += [f"{name} d={d}: {v}" for v in Audit(lc, physics(hw, model, d, fn is schedule_tiled), d, r).violations()]
    assert audited > 0
    assert not problems, "\n".join(problems[:20])


def test_the_audit_catches_a_broken_trace():
    """The auditor itself: a trace with a visit over capacity, a doubled round and a dropped operation fails."""
    model = load_model(ROOT / "configs/model/default.yaml")
    hw = HardwareModel.from_config(load_hardware(hardware_path("gen3")))
    lc = lowered("toffoli", {}, model)
    r = schedule_once(schedule, lc, hw, model, 3, 2, 1, record_trace=True)
    ph = physics(hw, model, 3, False)
    assert Audit(lc, ph, 3, r).violations() == []
    v0 = r.visits[0]
    v0.ions = int(hw.S) + 1                                           # over capacity
    r.visits[1].items = list(r.visits[1].items) + ["D0"]               # a second round for D0 in sweep 0?
    dropped = next(v for v in r.visits if v.ops)
    dropped.ops = []                                                  # an operation never runs
    out = Audit(lc, ph, 3, r).violations()
    rules = {line.split(":")[0] for line in out}
    assert {"zone", "ops"} <= rules
