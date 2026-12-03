"""L2: solver.py at work: the one budget, the synthesis scan, pruning, the catalogue, the chip scan per circuit, reported figures."""

from dataclasses import replace
import pytest
from conftest import HW_PATH
from ion_estimator.config import ConfigError, load_hardware, load_model
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.solver import budget_shares, estimate, evaluate_point, synthesis_totals
import random
from conftest import HW_PATH, ROOT, with_hw
from ion_estimator.circuit import Circuit
from ion_estimator.config import load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import (Demand, FactoryChoice, Ids, Supply, YStateSupply, build_design,
                                                make_factory, prune_designs, run_distance, y_design)
from ion_estimator.hardware import HardwareModel
from ion_estimator.qec import ions_per_patch, p_logical
from ion_estimator.scheduler import schedule
from ion_estimator.solver import estimate
from ion_estimator.tiled import schedule_tiled
import json
import sys
import warnings
from conftest import ROOT
from ion_estimator.factories import (FactoryChoice, YStateSupply, build_design, injection_error,
                                                prune_designs)
import csv
import gzip
import yaml
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.factories import FactoryChoice, YStateSupply
from ion_estimator.report import POINT_COLUMNS, write_job
from ion_estimator.scheduler import QubitProfile
from ion_estimator.solver import DEFAULT_TILES, PointResult, estimate, pareto, tile_counts

OPTIMISTIC = ROOT / "configs/hardware/old_configs/qccd_very_optimistic.yaml"

APOLLO = ROOT / "configs/hardware/old_configs/qccd_2029_apollo_roadmap.yaml"

def run(circ, hw, model, d=3, F_T=1, F_Y=1, spec=None, fn=schedule, **kw):
    lc = lower(circ, 0.0, model.rotation_synthesis, model.measure_all_at_end)
    fac = FactoryChoice(spec, hw, model.factory) if spec else make_factory(model.factory, hw)
    return fn(lc, hw, model, d, F_T, F_Y, fac, YStateSupply(hw), DecoderModel.from_hardware(hw), **kw)

INJ = {"design": "injection"}

GEN = {n: ROOT / f"configs/hardware/gen{n}.yaml" for n in range(7)}

def small_estimate(circ, gen, model):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return estimate(circ, load_hardware(GEN[gen]), model)

def run_tiled(circ, gen, model, d, G, total, placement="per_tile", ft=0):
    hw = replace(HardwareModel.from_config(load_hardware(GEN[gen])), G=G)
    m = replace(model, helper_placement=placement)
    lc = lower(circ, 0.0, m.rotation_synthesis, m.measure_all_at_end)
    fac = FactoryChoice({"design": "injection"}, hw, m.factory)
    return schedule_tiled(lc, hw, m, d, total, 1, fac, YStateSupply(hw), DecoderModel.from_hardware(hw),
                          factory_tiles=ft, F_T_total=total)


@pytest.mark.decision(37, 48)
def test_point_is_judged_on_the_sum(hw, model):
    """A point passes when P_mem + P_T + P_Y fits ε − P_syn, whatever the mix; it fails by the sum."""
    lc = lower(build("toffoli"), 0.0, model.rotation_synthesis)
    # a budget that cannot bind: an over-budget point is stopped early (decision 66), so its total is partial
    p = evaluate_point(lc, hw, replace(model, error_budget=1.0), 5, 1, 1)
    total = p.P_mem + p.P_T + p.P_Y
    assert p.P_fail == pytest.approx(total)
    tight = evaluate_point(lc, hw, replace(model, error_budget=total * 0.99), 5, 1, 1)
    loose = evaluate_point(lc, hw, replace(model, error_budget=total * 1.01), 5, 1, 1)
    assert not tight.accepted and "error over budget" in tight.reasons[0]
    assert loose.accepted, loose.reasons
    # no term has a share of its own: the largest term alone exceeds a third of the loose budget
    assert max(loose.P_mem, loose.P_T, loose.P_Y) > loose.P_fail / 3


@pytest.mark.decision(37, 48)
def test_synthesis_total_comes_off_the_budget(hw, model):
    lc = lower(build("qft", n=3), model.error_budget / 2, model.rotation_synthesis)
    p = evaluate_point(lc, hw, model, 7, 2, 1, P_syn=model.error_budget / 2)
    assert p.P_syn == pytest.approx(model.error_budget / 2)
    assert p.P_fail == pytest.approx(p.P_mem + p.P_T + p.P_Y + p.P_syn)
    assert p.accepted == (p.P_mem + p.P_T + p.P_Y <= model.error_budget / 2 + 1e-12)


@pytest.mark.decision(37, 48)
def test_synthesis_total_is_scanned_only_with_rotations(model):
    assert synthesis_totals(model, has_rotations=False) == [0.0]
    eps = model.error_budget
    assert synthesis_totals(model, has_rotations=True) == pytest.approx([eps * 0.1, eps / 3, eps * 0.5])
    m = replace(model, scan_d=(5,), scan_F_T=(1,), scan_F_Y=(1,))
    hw = load_hardware(HW_PATH)
    plain = estimate(build("toffoli"), hw, m)
    assert plain.budget["synthesis"] == [0.0] and len(plain.points) == 1
    rot = estimate(build("qft", n=3), hw, m)
    assert len(rot.points) == 3
    # a smaller synthesis total means more T gates per rotation
    t_per = [p.t_per_rotation for p in rot.points]
    assert t_per[0] > t_per[1] > t_per[2]
    assert [p.P_syn for p in rot.points] == pytest.approx(rot.budget["synthesis"])


@pytest.mark.decision("35-49")
def test_pruning_by_need_and_by_dominance(hw, model):
    des = [build_design(s, hw, model.factory, 7) for s in
           ({"design": "cultivation"}, {"design": "15to1"}, {"design": "hybrid", "k": 4})]
    keep, dropped = prune_designs(des, e_need=1e-30)
    assert keep == [] and all("best output error" in why for why in dropped.values())
    keep, dropped = prune_designs(des, e_need=1.0)
    assert 0 in keep                                  # one cultivation patch: nothing is smaller
    for i, why in dropped.items():
        assert "no larger, no slower and no worse" in why


@pytest.mark.decision("35-49")
def test_catalogue_names_the_design_of_each_point():
    m = replace(load_model(ROOT / "configs/model/catalogue.yaml"), scan_d=(3,), scan_F_T=(1,), scan_F_Y=(1,))
    res = estimate(build("toffoli"), load_hardware(OPTIMISTIC), m)
    assert len({p.factory_design for p in res.points}) > 3
    assert res.frontier and all(p.blueprint["factory_design"] == p.factory_design for p in res.frontier)
    assert any(p.reasons and "pruned" in p.reasons[0] for p in res.points)


@pytest.mark.decision("35-49")
def test_tile_count_scanned_per_point():
    m = replace(load_model(ROOT / "configs/model/tiled.yaml"), scan_d=(3,), scan_F_T=(1,), scan_F_Y=(1,),
                scan_tiles=(1, 4))
    res = estimate(build("ghz", n=10), load_hardware(APOLLO, G=1, crystal_ions=4), m)
    assert sorted(p.blueprint["tiles"] for p in res.points) == [1, 4]


@pytest.mark.decision("35-49")
def test_two_level_design_schedules(model):
    hw = HardwareModel.from_config(load_hardware(OPTIMISTIC))
    sr = run(build("toffoli"), hw, model, d=3, spec={"design": "hybrid", "k": 4})
    assert sr.feasible and sr.n_T == 7
    assert sr.runtime >= sr.lower_bound["bound"] * (1 - 1e-12)
    assert sr.factory_design.startswith("hybrid:k4")


@pytest.mark.decision(51)
def test_injection_pruned_when_it_cannot_meet_the_need(hw, model):
    des = [build_design(s, hw, model.factory, 7) for s in (INJ, {"design": "15to1"})]
    keep, dropped = prune_designs(des, e_need=des[0].p_out_nom / 2)
    assert 0 in dropped and "best output error" in dropped[0]
    keep, _ = prune_designs(des, e_need=1.0)
    assert 0 in keep                                  # the smallest and fastest design survives


@pytest.mark.decision(51)
def test_catalogue_picks_injection_for_few_t_gates():
    m = replace(load_model(ROOT / "configs/model/catalogue.yaml"), scan_d=(3, 5), scan_F_T=(1,), scan_F_Y=(1,))
    res = estimate(build("toffoli"), load_hardware(APOLLO), m)
    assert any(p.factory_design.startswith("injection") for p in res.frontier)


@pytest.mark.decision("52-63")
def test_tile_count_is_scanned_on_a_generation_file():
    m = load_model(ROOT / "configs/model/tiled.yaml")
    cfg = load_hardware(GEN[3])
    assert tile_counts(m, cfg, HardwareModel.from_config(cfg)) == list(DEFAULT_TILES)
    old = load_hardware(hardware_path("qccd_2029_apollo_roadmap"), G=4, crystal_ions=4)     # a variant asked for
    assert tile_counts(m, old, HardwareModel.from_config(old)) == [4]
    flat = load_model(ROOT / "configs/model/default.yaml")
    assert tile_counts(flat, cfg, HardwareModel.from_config(cfg)) == [1]


@pytest.mark.decision("52-63")
def test_placement_and_factory_tiles_are_scanned(roadmap):
    res = small_estimate(build("toffoli"), 4, replace(roadmap, skip_dominated=False))
    seen = {(p.placement, p.blueprint.get("n_F")) for p in res.points if p.accepted}
    assert ("distributed", 0) in seen and ("centralized", 1) in seen and ("centralized", 2) in seen
    # centralized on n_F tiles needs a data tile left: never tried on one tile
    assert not any(p.placement == "centralized" and p.blueprint.get("tiles") == 1 for p in res.points if p.accepted)
    assert all(p.blueprint["generation"] == 4 for p in res.frontier)


@pytest.mark.decision("52-63")
def test_F_T_is_the_chip_total(roadmap):
    circ = build("parallel_t", n=6, layers=4)            # at d = 5 on generation 3 one visit holds one data patch
    one = run_tiled(circ, 3, roadmap, 5, 4, 1)
    assert not one.feasible and "fewer factories than data tiles" in one.reason
    for total in (4, 6):                                  # spread evenly; 6 over 4 tiles gives 2, 2, 1, 1
        r = run_tiled(circ, 3, roadmap, 5, 4, total)
        assert r.feasible and r.layout["F_T_total"] == total
    cen = run_tiled(circ, 3, roadmap, 5, 4, 3, "factory_tiles", 2)
    assert cen.feasible and cen.layout["F_T_total"] == 3 and cen.layout["factory_tiles"] == 2
    few = run_tiled(circ, 3, roadmap, 5, 4, 1, "factory_tiles", 2)
    assert not few.feasible and "fewer factories than factory tiles" in few.reason


@pytest.mark.decision("52-63")
def test_zones_too_small_are_counted_not_scheduled(roadmap):
    res = small_estimate(build("toffoli"), 1, roadmap)       # generation 1: 32 ions, two d = 3 patches need 34
    assert res.n_scheduled == 0 and res.n_zone_too_small > 0 and not res.frontier


@pytest.mark.decision("52-63")
def test_reported_figures(roadmap):
    res = small_estimate(build("toffoli"), 4, roadmap)
    assert res.frontier
    on = {id(p) for p in res.frontier}
    for p in res.points:
        if id(p) in on:
            peak = max(sum(seg[1:]) for seg in p.qubit_profile)
            assert peak == p.physical_qubits == sum(p.qubit_breakdown.values())      # the profile keeps the peak
            assert set(p.qubit_breakdown) == {"data", "factory", "y_units", "stock"}  # four kinds (decision 64)
            assert 0 < p.avg_qubits <= p.physical_qubits
            assert p.chip_places >= p.blueprint["tiles"] * p.blueprint["zone_ions"]
            assert {"generation", "placement", "n_F", "F_T_total", "tiles", "zone_ions_used"} <= set(p.blueprint)
        else:
            assert p.qubit_profile == []                 # kept for frontier points only
