"""L2: tiled.py at work: routes, factory tiles, stock slots, residency."""

from collections import Counter
from dataclasses import replace
import pytest
from conftest import ROOT
from ion_estimator.config import load_hardware, load_model
from ion_estimator.hardware import HardwareModel
from ion_estimator.layout import (build_chip, queue_time, ring_slots, rings_for, route_time,
                                             t_cross, t_interval, tile_grid)
from ion_estimator.library import build
from ion_estimator.lowering import LogicalOp
from ion_estimator.placement import (cnot_pairs, cross_tile_cnots, greedy_placement, may_stay,
                                                traveller)
from ion_estimator.solver import estimate, evaluate_point
import random
from conftest import HW_PATH, ROOT, with_hw
from ion_estimator.circuit import Circuit
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import (Demand, FactoryChoice, Ids, Supply, YStateSupply, build_design,
                                                make_factory, prune_designs, run_distance, y_design)
from ion_estimator.lowering import lower
from ion_estimator.qec import ions_per_patch, p_logical
from ion_estimator.scheduler import schedule
from ion_estimator.solver import estimate
from ion_estimator.tiled import schedule_tiled
import csv
import gzip
import json
import sys
import warnings
import yaml
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.factories import FactoryChoice, YStateSupply
from ion_estimator.report import POINT_COLUMNS, write_job
from ion_estimator.scheduler import QubitProfile
from ion_estimator.solver import DEFAULT_TILES, PointResult, estimate, pareto, tile_counts

APOLLO = ROOT / "configs/hardware/old_configs/qccd_2029_apollo_roadmap.yaml"

def hw_of(G=1, c="patch", **kw):
    hw = HardwareModel.from_config(load_hardware(APOLLO, G=G, crystal_ions=c))
    return replace(hw, **kw) if kw else hw

def run(circ, hw, model, d=3, F_T=1, F_Y=1, spec=None, fn=schedule, **kw):
    lc = lower(circ, 0.0, model.rotation_synthesis, model.measure_all_at_end)
    fac = FactoryChoice(spec, hw, model.factory) if spec else make_factory(model.factory, hw)
    return fn(lc, hw, model, d, F_T, F_Y, fac, YStateSupply(hw), DecoderModel.from_hardware(hw), **kw)

GEN = {n: ROOT / f"configs/hardware/gen{n}.yaml" for n in range(7)}


@pytest.mark.decision("27-33")
def test_routed_single_zone_is_close_to_v11(model, tiled):
    """G = 1, whole patch: routed trips instead of d·√N; the frontier moves by less than 25%."""
    for name, kw in (("toffoli", {}), ("cuccaro_adder", {"n": 2})):
        v11 = estimate(build(name, **kw), load_hardware(APOLLO), model).frontier[0]
        v12 = estimate(build(name, **kw), load_hardware(APOLLO, G=1, crystal_ions="patch"), tiled).frontier[0]
        assert v12.runtime == pytest.approx(v11.runtime, rel=0.25)
        assert v12.physical_qubits == v11.physical_qubits


@pytest.mark.decision("27-33")
def test_factory_tiles_deliver_and_need_a_data_tile():
    m = replace(load_model(ROOT / "configs/model/tiled_factory_tiles.yaml"), scan_d=(3,), scan_F_T=(1,),
                scan_F_Y=(1,), scan_factory_tiles=(1,))
    p = estimate(build("toffoli"), load_hardware(APOLLO, G=4, crystal_ions=4), m).points[0]
    assert p.accepted and p.schedule.n_deliveries >= 7 and p.layout["factory_tiles"] == 1
    # one tile cannot hold a factory tile and data: the solver does not try it (decision 57: n_F < G),
    # and the scheduler itself rejects it
    assert estimate(build("toffoli"), load_hardware(APOLLO, G=1, crystal_ions=4), m).points == []
    from ion_estimator.lowering import lower
    lc = lower(build("toffoli"), 0.0, m.rotation_synthesis, m.measure_all_at_end)
    p1 = evaluate_point(lc, hw_of(G=1, c=4), m, 3, 1, 1, factory_tiles=1)
    assert not p1.accepted and "no data tile left" in p1.reasons[0]


@pytest.mark.decision("27-33")
def test_transport_share_reported(tiled):
    m = replace(tiled, scan_d=(3,), scan_F_T=(1,), scan_F_Y=(1,))
    p = estimate(build("toffoli"), load_hardware(APOLLO, G=1, crystal_ions=4), m).points[0]
    assert 0.0 < p.transport_share < 1.0
    assert p.layout["crystals_per_patch"] == 5      # 17 ions at d = 3, 4 per crystal


@pytest.mark.decision("27-33")
def test_residency_saves_transport_only_where_patches_stay(model):
    off = replace(model, zone_residency=False)
    hw = load_hardware(APOLLO)
    small_on, small_off = (estimate(build("toffoli"), hw, m).frontier[0] for m in (model, off))
    assert small_on.runtime < 0.7 * small_off.runtime            # d = 3: every patch fits one visit
    assert small_on.runtime >= small_on.lower_bound["bound"]
    big_on, big_off = (estimate(build("cuccaro_adder", n=3), hw, m).frontier[0] for m in (model, off))
    # patches take turns, so almost nothing stays (a visit repeats only while factories are idle)
    assert big_off.runtime * 0.98 <= big_on.runtime <= big_off.runtime * (1 + 1e-9)


@pytest.mark.decision("35-49")
def test_tiled_stock_takes_and_returns_slots():
    m = load_model(ROOT / "configs/model/tiled.yaml")
    hw = HardwareModel.from_config(load_hardware(APOLLO, G=4, crystal_ions=4))
    a = run(build("cuccaro_adder", n=2), hw, m, d=3, F_T=2, F_Y=1, fn=schedule_tiled)
    b = run(build("cuccaro_adder", n=2), hw, replace(m, max_stock_T=1, max_stock_Y=1), d=3, F_T=2, F_Y=1,
            fn=schedule_tiled)
    assert a.feasible and b.feasible and a.n_T == b.n_T == 28
    assert a.runtime >= a.lower_bound["bound"] * (1 - 1e-12)


@pytest.mark.decision("52-63")
def test_centralized_factories_do_not_stall_on_a_spare_state_elsewhere(roadmap):
    """Found 2026-11-13: supply was counted chip-wide, so a spare magic state delivered to one data tile
    hid the demand of another and the last T gates waited forever ("schedule stalled")."""
    m = replace(roadmap, helper_placement="factory_tiles")
    hw = replace(HardwareModel.from_config(load_hardware(GEN[4])), G=4)
    lc = lower(build("qk_draper_adder", n=3), 0.001, m.rotation_synthesis, m.measure_all_at_end)
    fac = FactoryChoice({"design": "cultivation", "variant": "sahay", "check_distance": 3}, hw, m.factory)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = schedule_tiled(lc, hw, m, 5, 4, 1, fac, YStateSupply(hw), DecoderModel.from_hardware(hw),
                           factory_tiles=1, F_T_total=4)
    assert r.feasible and r.n_T == lc.counts["T"] and r.layout["data_tiles"] == 2
