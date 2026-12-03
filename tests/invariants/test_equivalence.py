"""L3: runs that must agree: fast path and built path, options that must change nothing, seeds that must reproduce."""

import random
from dataclasses import fields, replace
import pytest
from conftest import ROOT
from ion_estimator.config import load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import YStateSupply, make_factory
from ion_estimator.config import hardware_path
from ion_estimator.hardware import HardwareModel
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.scheduler import schedule
from ion_estimator.tiled import schedule_tiled
import shutil
from ion_estimator import intervals
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.fits import link
from ion_estimator.intervals import (IntervalCurve, IntervalTable, assumed_tau_star, check_distances,
                                                load_interval_table)
from dataclasses import replace
from ion_estimator import solver
from ion_estimator.solver import estimate
import csv
import gzip
import json
import sys
import warnings
import yaml
from ion_estimator.factories import FactoryChoice, YStateSupply
from ion_estimator.report import POINT_COLUMNS, write_job
from ion_estimator.scheduler import QubitProfile
from ion_estimator.solver import DEFAULT_TILES, PointResult, estimate, pareto, tile_counts
from collections import Counter
from ion_estimator.layout import (build_chip, queue_time, ring_slots, rings_for, route_time,
                                             t_cross, t_interval, tile_grid)
from ion_estimator.lowering import LogicalOp
from ion_estimator.placement import (cnot_pairs, cross_tile_cnots, greedy_placement, may_stay,
                                                traveller)
from ion_estimator.solver import estimate, evaluate_point
from conftest import HW_PATH, ROOT, with_hw
from ion_estimator.circuit import Circuit
from ion_estimator.factories import (Demand, FactoryChoice, Ids, Supply, YStateSupply, build_design,
                                                make_factory, prune_designs, run_distance, y_design)
from ion_estimator.qec import ions_per_patch, p_logical
from helpers import CIRCUITS, HW, lowered, run_three, same

FLAT_MODELS = {
    "cultivation": {},
    "distillation": {"model": "distillation"},
    "random draws": {"model": "random"},
    "S always": {"s_correction_policy": "always"},
    "S random": {"s_correction_policy": "random"},
    "no residency": {"zone_residency": False},
}

TILED = [("tiled", 1, "patch"), ("tiled", 4, 2), ("tiled", "max", 4),
         ("tiled_factory_tiles", 4, 4), ("tiled_distillation", 4, 4)]

WAITS = (0.0, 1e-3, 5e-3, 2e-2, 1e-1)

RATIOS = (1.0, 0.97, 1.3, 2.5, 9.0)          # 0.97: a short-wait point measured below 1 (sampling noise)

def table(tau=0.01, ds=(3, 5)) -> IntervalTable:
    return IntervalTable("test", "interval_test.yaml", {d: IntervalCurve(tau, WAITS, RATIOS) for d in ds})

TUNED = {
    "assumed": {"round_interval": "tuned"},
    "assumed, no refresh": {"round_interval": "tuned", "round_interval_refresh": False},
    "simulated": {"round_interval": "tuned", "interval_table": table()},
    "simulated, stock too": {"round_interval": "tuned", "interval_table": table(),
                             "round_interval_patches": "data_and_stock"},
}

def run_lc(fn, lc, hw, model, d=3, F_T=0, F_Y=0, **kw):
    """One schedule (GHZ needs no factories, hence F_T = F_Y = 0)."""
    factory, ysup, dec = make_factory(model.factory, hw), YStateSupply(hw), DecoderModel.from_hardware(hw)
    return fn(lc, hw, model, d, F_T, F_Y, factory, ysup, dec, rng=random.Random(0), **kw)

def gen4_flat():
    return HardwareModel.from_config(load_hardware(hardware_path("gen4")))

def ghz_lc(model, n=8):
    return lower(build("ghz", n=n), 0.0, model.rotation_synthesis, model.measure_all_at_end)

def _model():
    return replace(load_model(ROOT / "configs/model/roadmap.yaml"), scan_d=(3, 5, 7), scan_F_T=(1, 2, 4),
                   scan_F_Y=(1,))

def _without_stop(monkeypatch):
    for name in ("schedule", "schedule_tiled"):
        fn = getattr(solver, name)
        monkeypatch.setattr(solver, name, lambda *a, _fn=fn, **kw: _fn(*a, **{**kw, "error_limit": None}))

GEN = {n: ROOT / f"configs/hardware/gen{n}.yaml" for n in range(7)}

def small_estimate(circ, gen, model):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return estimate(circ, load_hardware(GEN[gen]), model)

APOLLO = ROOT / "configs/hardware/old_configs/qccd_2029_apollo_roadmap.yaml"

def run(circ, hw, model, d=3, F_T=1, F_Y=1, spec=None, fn=schedule, **kw):
    lc = lower(circ, 0.0, model.rotation_synthesis, model.measure_all_at_end)
    fac = FactoryChoice(spec, hw, model.factory) if spec else make_factory(model.factory, hw)
    return fn(lc, hw, model, d, F_T, F_Y, fac, YStateSupply(hw), DecoderModel.from_hardware(hw), **kw)


@pytest.mark.parametrize("variant", list(FLAT_MODELS))
@pytest.mark.parametrize("hw_name", list(HW))
def test_flat_scheduler_identical_with_and_without_skipping(variant, hw_name):
    spec = dict(FLAT_MODELS[variant])
    model = load_model(ROOT / f"configs/model/{spec.pop('model', 'default')}.yaml")
    model = replace(model, **spec)
    hw = HardwareModel.from_config(load_hardware(HW[hw_name]))
    checked = 0
    for name, kw in CIRCUITS:
        lc = lowered(name, kw, model)
        for d, F_T, F_Y in ((3, 1, 1), (5, 2, 1), (5, 1, 2)):
            for seed in (0, 7):
                a, b, c = run_three(schedule, lc, hw, model, d, F_T, F_Y, seed)
                assert same(a, b) and same(a, c), (name, d, F_T, F_Y, seed)
                checked += a["feasible"]
    assert checked > 0


@pytest.mark.parametrize("model_name,G,c", TILED)
@pytest.mark.parametrize("hw_name", ["qccd_2029_apollo_roadmap", "qccd_very_optimistic"])
def test_tiled_scheduler_identical_with_and_without_skipping(model_name, G, c, hw_name):
    model = load_model(ROOT / f"configs/model/{model_name}.yaml")
    hw = HardwareModel.from_config(load_hardware(HW[hw_name], G=G, crystal_ions=c))
    ft = 1 if model.helper_placement == "factory_tiles" else 0
    checked = 0
    for name, kw in CIRCUITS:
        lc = lowered(name, kw, model)
        for d, F_T, F_Y in ((3, 1, 1), (5, 2, 1)):
            a, b, c3 = run_three(schedule_tiled, lc, hw, model, d, F_T, F_Y, 0, factory_tiles=ft)
            assert same(a, b) and same(a, c3), (name, d, F_T, F_Y)
            checked += a["feasible"]
    assert checked > 0


@pytest.mark.decision(71)
@pytest.mark.parametrize("variant", list(TUNED))
@pytest.mark.parametrize("hw_name", ["qccd_2029_apollo_roadmap", "qccd_very_optimistic"])
def test_flat_tuned_identical_with_and_without_skipping(variant, hw_name):
    model = replace(load_model(ROOT / "configs/model/default.yaml"), **TUNED[variant])
    hw = HardwareModel.from_config(load_hardware(HW[hw_name]))
    checked = 0
    for name, kw in CIRCUITS + [("ghz", {"n": 8})]:
        lc = lowered(name, kw, model)
        for d, F_T, F_Y in ((3, 1, 1), (5, 2, 1)):
            a, b, c = run_three(schedule, lc, hw, model, d, F_T, F_Y, 0)
            assert same(a, b) and same(a, c), (name, d, F_T, F_Y)
            checked += a["feasible"]
    assert checked > 0


@pytest.mark.decision(71)
@pytest.mark.parametrize("variant", ["assumed", "simulated", "simulated, stock too"])
@pytest.mark.parametrize("model_name,G,c", [("tiled", 4, 2), ("tiled_factory_tiles", 4, 4)])
def test_tiled_tuned_identical_with_and_without_skipping(variant, model_name, G, c):
    model = replace(load_model(ROOT / f"configs/model/{model_name}.yaml"), **TUNED[variant])
    hw = HardwareModel.from_config(load_hardware(HW["qccd_2029_apollo_roadmap"], G=G, crystal_ions=c))
    ft = 1 if model.helper_placement == "factory_tiles" else 0
    checked = 0
    for name, kw in CIRCUITS + [("ghz", {"n": 8})]:
        lc = lowered(name, kw, model)
        for d, F_T, F_Y in ((3, 1, 1), (5, 2, 1)):
            a, b, c3 = run_three(schedule_tiled, lc, hw, model, d, F_T, F_Y, 0, factory_tiles=ft)
            assert same(a, b) and same(a, c3), (name, d, F_T, F_Y)
            checked += a["feasible"]
    assert checked > 0


@pytest.mark.decision(71)
def test_tau_star_none_gives_every_sweep(monkeypatch):
    """With no worthwhile wait the tuned case is the every-sweep schedule (only the report differs)."""
    monkeypatch.setattr(intervals, "assumed_tau_star", lambda *a: None)
    model = load_model(ROOT / "configs/model/default.yaml")
    hw = gen4_flat()
    lc = ghz_lc(model)
    a = run_lc(schedule, lc, hw, model)
    b = run_lc(schedule, lc, hw, replace(model, round_interval="tuned"))
    skip = {"interval", "bottleneck_shares", "sweeps", "visits"}
    assert all(same(getattr(a, f.name), getattr(b, f.name)) for f in fields(a) if f.name not in skip)
    assert b.interval["rounds_skipped"] == 0 and b.interval["tau_star"] is None


@pytest.mark.decision(66)
@pytest.mark.parametrize("circ,kw,gen", [("t_ladder", {"n_t": 20}, 2), ("cuccaro_adder", {"n": 2}, 3)])
def test_stop_leaves_accepted_points_unchanged(monkeypatch, circ, kw, gen):
    hw, m = load_hardware(ROOT / f"configs/hardware/gen{gen}.yaml"), _model()
    fast = estimate(build(circ, **kw), hw, m)
    _without_stop(monkeypatch)
    full = estimate(build(circ, **kw), hw, m)
    key = lambda p: (p.d, p.F_T, p.F_Y, p.placement, p.factory_tiles, p.factory_design, p.layout.get("G"))  # noqa: E731
    fig = lambda ps: sorted((key(p), p.physical_qubits, p.runtime, p.P_fail) for p in ps)                 # noqa: E731
    assert fig(fast.frontier) == fig(full.frontier)
    assert fig(p for p in fast.points if p.accepted) == fig(p for p in full.points if p.accepted)
    # the stopped points are the over-budget ones, each cut short
    over_fast = [p for p in fast.points if p.reasons and p.reasons[0].startswith("error over budget")]
    over_full = [p for p in full.points if p.reasons and p.reasons[0].startswith("error over budget")]
    assert over_fast and len(over_fast) == len(over_full)
    assert all("stopped at sweep" in p.reasons[0] for p in over_fast)
    assert sum(p.n_sweeps for p in over_fast) < sum(p.n_sweeps for p in over_full)
    eps = m.error_budget
    assert all(p.P_mem + p.P_T + p.P_Y > eps - p.P_syn for p in over_fast)


@pytest.mark.decision("52-63")
@pytest.mark.parametrize("circ, gen", [(("toffoli", {}), 3), (("toffoli", {}), 5), (("cuccaro_adder", {"n": 2}), 4)])
def test_skipping_leaves_the_frontier_unchanged(roadmap, circ, gen):
    c = build(circ[0], **circ[1])
    fast = small_estimate(c, gen, roadmap)
    full = small_estimate(c, gen, replace(roadmap, skip_dominated=False))
    key = lambda r: [(p.physical_qubits, p.runtime, p.d, p.placement, p.factory_design) for p in r.frontier]   # noqa: E731
    assert key(fast) == key(full) and fast.frontier
    assert fast.n_skipped > 0 and fast.n_scheduled < full.n_scheduled and full.n_skipped == 0
    # every point stays above the floors it was given
    for p in full.points:
        if p.accepted:
            assert p.physical_qubits >= p.floors["qubits"] and p.runtime >= p.floors["runtime"] * (1 - 1e-9)
        assert not any("INTERNAL" in r for r in p.reasons)


@pytest.mark.decision("27-33")
def test_zero_transport_tiled_equals_flat(model, tiled):
    """With all transport free, G = 1: the tiled scheduler reproduces the flat one exactly (same visits,
    same cooling decisions under residency), so the operation logic is shared."""
    from ion_estimator.lowering import lower
    zero = dict(t_hop=0.0, t_split=0.0, t_merge=0.0, t_junction_in=0.0, t_junction_out=0.0)
    hw = replace(HardwareModel.from_config(load_hardware(APOLLO)), **zero)
    # The flat model caps the stock; the tiled chip limits it by free slots (decision 36). With a cap
    # that never binds the two hold the same states, so the schedules can be compared.
    model, tiled = (replace(m, max_stock_T=8, max_stock_Y=8) for m in (model, tiled))
    for name, kw in (("toffoli", {}), ("cuccaro_adder", {"n": 3}), ("mcx", {"n_controls": 4})):
        lc = lower(build(name, **kw), 1e-3, model.rotation_synthesis, model.measure_all_at_end)
        for d, F_T, F_Y in ((3, 1, 1), (5, 3, 2)):
            a = evaluate_point(lc, hw, model, d, F_T, F_Y)
            b = evaluate_point(lc, hw, tiled, d, F_T, F_Y)
            assert (a.n_sweeps, a.physical_qubits) == (b.n_sweeps, b.physical_qubits)
            assert b.runtime == pytest.approx(a.runtime, rel=1e-12)
            assert b.P_mem == pytest.approx(a.P_mem, rel=1e-9)
            assert b.P_T == pytest.approx(a.P_T, rel=1e-9)
            assert b.P_Y == pytest.approx(a.P_Y, rel=1e-9)


@pytest.mark.decision("35-49")
def test_seeded_runs_reproduce(hw, model):
    m = replace(model, factory_output="random", s_correction_policy="random")
    a = run(build("toffoli"), hw, m, d=5, rng=random.Random(3))
    b = run(build("toffoli"), hw, m, d=5, rng=random.Random(3))
    assert (a.runtime, a.P_T, a.P_Y) == (b.runtime, b.P_T, b.P_Y)
