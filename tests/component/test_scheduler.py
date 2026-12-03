"""L2: scheduler.py (one zone) at work: idle clocks, helper errors, factories as phases, decoder windows, S corrections, random draws."""

import random
from dataclasses import replace
import pytest
from conftest import HW_PATH, ROOT, with_hw
from ion_estimator.circuit import Circuit
from ion_estimator.config import load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import (Demand, FactoryChoice, Ids, Supply, YStateSupply, build_design,
                                                make_factory, prune_designs, run_distance, y_design)
from ion_estimator.hardware import HardwareModel
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.qec import ions_per_patch, p_logical
from ion_estimator.scheduler import schedule
from ion_estimator.solver import estimate
from ion_estimator.tiled import schedule_tiled
import math
from conftest import with_hw
from ion_estimator.factories import YStateSupply, make_factory
from ion_estimator.solver import evaluate_point, pareto
import json
import sys
import warnings
from conftest import ROOT
from ion_estimator.factories import (FactoryChoice, YStateSupply, build_design, injection_error,
                                                prune_designs)
from ion_estimator.config import ConfigError, hardware_variants, load_hardware, load_model
from ion_estimator.qec import ions_per_patch
import statistics
from conftest import HW_PATH, ROOT
from ion_estimator.config import ConfigError, load_hardware, load_model
from ion_estimator.factories import Ids, Supply, build_design, geometric_attempts, y_design
import shutil
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.erasure import (ErasureTable, erasure_factor, load_erasure_table, loss_overheads,
                                              poisson_quantile)
from ion_estimator.fits import link

OPTIMISTIC = ROOT / "configs/hardware/old_configs/qccd_very_optimistic.yaml"

def run(circ, hw, model, d=3, F_T=1, F_Y=1, spec=None, fn=schedule, **kw):
    lc = lower(circ, 0.0, model.rotation_synthesis, model.measure_all_at_end)
    fac = FactoryChoice(spec, hw, model.factory) if spec else make_factory(model.factory, hw)
    return fn(lc, hw, model, d, F_T, F_Y, fac, YStateSupply(hw), DecoderModel.from_hardware(hw), **kw)

def run_circuit(circ, hw, model, d=3, F_T=1, F_Y=1, trace=False):
    lc = lower(circ, model.error_budget / 3, model.rotation_synthesis, model.measure_all_at_end)
    return schedule(lc, hw, model, d, F_T, F_Y, make_factory(model.factory, hw), YStateSupply(hw),
                    DecoderModel.from_hardware(hw), record_trace=trace)

APOLLO = ROOT / "configs/hardware/old_configs/qccd_2029_apollo_roadmap.yaml"

INJ = {"design": "injection"}

def _run(circ, hw, model, fn=schedule, **kw):
    lc = lower(circ, 0.0, model.rotation_synthesis, model.measure_all_at_end)
    fac = FactoryChoice(INJ, hw, model.factory)
    return fn(lc, hw, model, 3, 1, 1, fac, YStateSupply(hw), DecoderModel.from_hardware(hw), **kw)

def gen4():
    return HardwareModel.from_config(load_hardware(hardware_path("gen4")))


@pytest.mark.decision("35-49")
def test_patches_that_stay_in_the_zone_have_no_idle_error(model):
    """Everything fits one visit and stays (zone residency): each round starts when the last one ended."""
    hw = HardwareModel.from_config(load_hardware(OPTIMISTIC))
    sr = run(build("ghz", n=4), hw, model, d=3, F_T=0, F_Y=0)
    assert sr.P_mem_idle == pytest.approx(0.0, abs=1e-18)
    assert sr.mean_p_eff == pytest.approx(hw.p_2q)


@pytest.mark.decision("35-49")
def test_idle_time_excludes_the_patch_own_visit(hw, model):
    """Two visits per sweep: a patch waits the other visit, not the whole sweep."""
    small = with_hw(hw, S=2 * ions_per_patch(3))            # two patches per visit
    circ = Circuit("pairs", 4)                              # four patches, two CNOT pairs, sweep after sweep
    for _ in range(6):
        circ.add("cx", 0, 1).add("cx", 2, 3)
    sr = run(circ, small, replace(model, zone_residency=False), d=3, F_T=0, F_Y=0, record_trace=True)
    full = [s for s in sr.sweeps if s.n_visits == 2 and s.live_patches == 4]
    s = next(b for a, b in zip(full, full[1:]) if a.duration == pytest.approx(b.duration))   # a steady sweep
    one_visit = s.duration / 2
    assert s.p_eff == pytest.approx(small.p_2q + one_visit / small.T2, rel=1e-6)
    assert s.p_eff < small.p_2q + s.duration / small.T2     # the old rule charged the whole sweep


@pytest.mark.decision("35-49")
def test_helper_errors_come_from_the_states_consumed(hw, model):
    sr = run(build("toffoli"), hw, model, d=5, F_T=1, F_Y=1)
    des = make_factory(model.factory, hw).design(5)
    # every magic state carries at least what its factory left, and it waited and was consumed
    assert sr.P_T > sr.n_T * des.p_out_nom * (1 - 1e-12)
    n_Y = sr.n_S_gates + sr.n_S_corrections
    assert sr.P_Y > n_Y * y_design(hw, 5).p_out_nom * (1 - 1e-12)


@pytest.mark.decision("35-49")
def test_unused_states_and_factories_add_no_error(hw, model):
    """A Clifford circuit with supply units switched on: nothing is ordered, so nothing is live or booked."""
    idle = run(build("ghz", n=4), hw, model, d=5, F_T=2, F_Y=2)
    none = run(build("ghz", n=4), hw, model, d=5, F_T=0, F_Y=0)
    assert idle.P_T == 0.0 and idle.P_Y == 0.0
    assert idle.peak_ions == none.peak_ions
    assert idle.runtime == pytest.approx(none.runtime)


@pytest.mark.decision("35-49")
def test_stock_waiting_raises_the_helper_term_not_the_memory_term(hw, model):
    """Without just-in-time production states wait in stock: their rounds land in P_T, not in P_mem."""
    circ = build("t_ladder", n_t=6)
    jit = run(circ, hw, model, d=5, F_T=2, F_Y=1)
    eager = run(circ, hw, replace(model, just_in_time=False), d=5, F_T=2, F_Y=1)
    assert eager.P_T / eager.n_T > jit.P_T / jit.n_T * (1 - 1e-12)


@pytest.mark.decision("35-49")
def test_only_the_running_phase_is_live(hw, model):
    """Cultivation: the small core while trying, the distance-d patch only while growing."""
    des = build_design({"design": "cultivation", "variant": "sahay", "check_distance": 3}, hw, model.factory, 7)
    sup = Supply(des, 1, "T", None, Ids(), jit=False)
    sizes = []
    sup.order(0)
    for _ in range(int(des.lead)):
        groups, singles = [], []
        sup.items(groups, singles)
        sizes.append(sum(it[0] for it in singles))
        sup.step()
    assert sizes[0] == 25 and sizes[-1] == ions_per_patch(7)
    assert sup.stock and sup.stock[0].e == pytest.approx(des.e_pass)        # no rounds charged here


@pytest.mark.decision("35-49")
def test_idle_factory_has_no_live_patches(hw, model):
    des = build_design({"design": "15to1"}, hw, model.factory, 5)
    sup = Supply(des, 2, "T", None, Ids())
    sup.order(0)                                     # no demand: nothing starts
    groups, singles = [], []
    sup.items(groups, singles)
    assert not groups and not singles
    sup.order(1)                                     # demand for one state: one unit starts
    sup.items(groups, singles)
    assert len(groups) == 8 and not singles          # the first CNOT layer: 16 patches, two by two
    sup.step()
    groups, singles = [], []
    sup.items(groups, singles)
    assert not groups and len(singles) == 16         # then plain rounds


@pytest.mark.decision("35-49")
@pytest.mark.parametrize("spec", [{"design": "hybrid", "k": 4}, {"design": "two_level", "k": 5}])
def test_two_level_units_collect_then_run(hw, model, spec):
    des = build_design(spec, hw, model.factory, 5)
    assert des.lower is not None and des.k == spec["k"]
    sup = Supply(des, 1, "T", None, Ids())
    sup.order(1)
    unit = sup.units[0]
    seen_buffer = 0
    for _ in range(2000):
        groups, singles = [], []
        sup.items(groups, singles)
        seen_buffer = max(seen_buffer, len(unit.buffer))
        upper = [g for g in groups if g[0][1][1] == unit.uid]
        if upper and unit.inputs:                    # consuming: each input shares a visit with its code patch
            assert len(upper) == 15 and all(len(g) == 2 for g in upper)
        elif upper:                                  # an encoding layer: the 16 code patches two by two
            assert len(upper) == 8
        sup.step()
        sup.order(1)
        if sup.stock:
            break
    assert len(sup.stock) == 1                       # data gets only the upper unit's output
    assert seen_buffer <= 15
    assert sup.units[0].active >= des.cycle - 1e-9


@pytest.mark.decision("35-49")
def test_just_in_time_frees_the_zone_in_clifford_stretches(hw, model):
    """Factories idle once the last T gate has its state: later sweeps carry fewer patches."""
    circ = Circuit("t_then_cliffords", 2).add("t", 0)
    for _ in range(30):
        circ.add("cx", 0, 1)
    jit = run(circ, hw, model, d=5, F_T=2, F_Y=1)
    eager = run(circ, hw, replace(model, just_in_time=False), d=5, F_T=2, F_Y=1)
    assert jit.runtime <= eager.runtime * (1 + 1e-9)
    assert jit.profile_summary["live_patches"]["avg"] < eager.profile_summary["live_patches"]["avg"]
    assert jit.P_mem <= eager.P_mem * (1 + 1e-9)


@pytest.mark.decision("35-49")
def test_cultivation_core_pays_for_waiting(hw, model):
    """The published cultivation error assumes no waiting; a core that waits between visits adds the
    idle part of the power law at the check distance. With nothing to wait for, nothing is added."""
    from ion_estimator.factories import patch_error
    assert patch_error(hw.p_2q, -3, hw.A, hw.p_th, hw.p_2q) == 0.0
    assert patch_error(2 * hw.p_2q, -3, hw.A, hw.p_th, hw.p_2q) > 0.0
    circ = build("t_ladder", n_t=4)
    roomy = run(circ, with_hw(hw, S=2000), model, d=5)              # everything stays in the zone
    tight = run(circ, with_hw(hw, S=2 * ions_per_patch(5)), model, d=5)   # the core waits its turn
    des = make_factory(model.factory, hw).design(5)
    grow = des.phases[1].rounds * p_logical(hw.p_2q, 5, hw.A, hw.p_th)
    assert roomy.P_T / roomy.n_T == pytest.approx(des.e_pass + grow + p_logical(hw.p_2q, 5, hw.A, hw.p_th * 6 / 7), rel=0.05)
    assert tight.P_T / tight.n_T > roomy.P_T / roomy.n_T


@pytest.mark.decision("35-49")
def test_factory_cnot_rounds_get_the_threshold_penalty(hw, model):
    """A round after a transversal CNOT is noisier, in a factory as between data patches: with a larger
    penalty per CNOT the distilled states get worse, cultivated ones (no CNOTs between patches) do not."""
    hw = with_hw(hw, S=4000, T2=1e30)                    # no waiting: only the CNOT rounds differ
    circ = build("t_ladder", n_t=3)
    out = {}
    for name, spec in (("15to1", {"design": "15to1_shrink"}), ("cult", {"design": "cultivation"})):
        for alpha in (0.0, 1 / 6):
            m = replace(model, alpha_th=alpha, s_correction_policy="always")
            sr = run(circ, hw, m, d=5, spec=spec)
            out[name, alpha] = sr.P_T / sr.n_T
    des = build_design({"design": "15to1_shrink"}, hw, model.factory, 5)
    pL0 = p_logical(hw.p_2q, des.phases[0].dist, hw.A, hw.p_th)
    pL1 = p_logical(hw.p_2q, des.phases[0].dist, hw.A, hw.p_th * 6 / 7)
    # four encoding layers, 16 patches each; in expected mode the attempt's errors are those of the one
    # attempt that passes, so they carry the nominal pass probability
    extra = 4 * 16 * (pL1 - pL0) * des.p_nom
    consume = p_logical(hw.p_2q, 5, hw.A, hw.p_th * 6 / 7) - p_logical(hw.p_2q, 5, hw.A, hw.p_th)
    assert out["15to1", 1 / 6] - out["15to1", 0.0] == pytest.approx(extra + consume, rel=1e-6)
    assert out["cult", 1 / 6] - out["cult", 0.0] == pytest.approx(consume, rel=1e-6)


@pytest.mark.decision("35-49")
def test_three_level_distillation(model):
    """Three levels: the top 15-to-1 is fed by two-level units, each fed by its own 15-to-1 units."""
    hw = HardwareModel.from_config(load_hardware(OPTIMISTIC))
    des = build_design({"design": "three_level", "k": 3, "k_lower": 5}, hw, model.factory, 3)
    assert des.name == "three_level:k3x5"
    assert des.lower.lower is not None and des.lower.lower.lower is None
    assert des.k == 3 and des.lower.k == 5
    two = build_design({"design": "two_level", "k": 5}, hw, model.factory, 3)
    assert des.lead > two.lead and des.peak_ions > two.peak_ions
    from ion_estimator.factories import design_specs
    assert design_specs(replace(model.factory, type="distillation", levels=3))[0]["design"] == "three_level"
    for mode in ("expected", "random"):
        a, b = (run(build("toffoli"), hw, replace(model, factory_output=mode), d=3,
                    spec={"design": "three_level", "k": 3, "k_lower": 5}, rng=random.Random(1), skip_idle=sk)
                for sk in (True, False))
        assert a.feasible and a.n_T == 7 and a.factory_design == "three_level:k3x5"
        assert a.runtime >= a.lower_bound["bound"] * (1 - 1e-12)
        assert (a.n_sweeps, a.peak_ions) == (b.n_sweeps, b.peak_ions)
        assert a.runtime == pytest.approx(b.runtime, rel=1e-9) and a.P_T == pytest.approx(b.P_T, rel=1e-9)


def test_bottleneck_shares_sum_to_one(hw, model):
    sr = run_circuit(build("toffoli"), hw, model)
    assert sum(sr.bottleneck_shares.values()) == pytest.approx(1.0)


def test_limit_T2_infinite_removes_idle_error(hw, model):
    sr = run_circuit(build("toffoli"), with_hw(hw, T2=1e30), model)
    assert sr.P_mem_idle == pytest.approx(0.0, abs=1e-15)
    assert sr.mean_p_eff == pytest.approx(hw.p_2q)


def test_error_may_rise_with_distance(hw, model):
    # Kept on purpose (design log): in a 100-ion zone, d=3 fits 5 patches per visit but d=5 only 2, so
    # sweeps at d=5 take about twice as long. With T2 = 1.5 s the extra idle error outweighs the
    # extra distance, and the logical error is worse at d=5.
    bad = with_hw(hw, T2=1.5, S=100)
    e3 = run_circuit(build("toffoli"), bad, model, d=3).P_mem
    e5 = run_circuit(build("toffoli"), bad, model, d=5).P_mem
    assert e5 > e3


def test_clifford_circuit_needs_no_factory(hw, model):
    lc = lower(build("ghz", n=4), 0.0, "ross_selinger")
    pr = evaluate_point(lc, hw, model, 7, 0, 0)
    assert pr.accepted, pr.reasons
    assert pr.n_T == 0 and pr.qubit_breakdown["factory"] == 0


def test_commuting_gate_does_not_wait_for_decoder(hw, model):
    # T then T on the same qubit: the second T commutes with the pending S and runs next sweep.
    # T then H: the H must wait for k rounds plus t_reaction.
    m = replace(model, s_correction_policy="always", max_stock_T=4)
    big_supply = replace(m, k=3)
    tt = run_circuit(Circuit("tt", 1).add("t", 0).add("t", 0), hw, big_supply, F_T=3, trace=True)
    th = run_circuit(Circuit("th", 1).add("t", 0).add("h", 0), hw, big_supply, F_T=3, trace=True)

    def sweep_of(sr, kind):
        for v in sr.visits:
            for o in v.ops:
                if o.startswith(kind + "("):
                    yield v.sweep

    t_sweeps = sorted(sweep_of(tt, "T"))
    assert t_sweeps[1] - t_sweeps[0] == 1
    t_sweep = next(sweep_of(th, "T"))
    h_sweep = next(sweep_of(th, "H"))
    assert h_sweep - t_sweep >= m.k            # k−1 more rounds, then t_reaction, then S, then H
    assert th.n_S_corrections == 1


def test_s_corrections_alternate(hw, model):
    sr = run_circuit(build("toffoli"), hw, model, F_T=2, F_Y=2)
    assert sr.n_T == 7
    assert sr.n_S_corrections <= math.ceil(7 / 2)


@pytest.mark.decision(51)
@pytest.mark.parametrize("fn", [schedule, schedule_tiled])
def test_injected_states_carry_their_error(model, fn):
    hw = HardwareModel.from_config(load_hardware(APOLLO))
    sr = _run(build("toffoli"), hw, model, fn=fn)
    assert sr.feasible and sr.n_T == 7
    # each consumed state carries at least the injection error and its growth rounds
    floor = build_design(INJ, hw, model.factory, 3).p_out_nom
    assert sr.P_T >= sr.n_T * floor * (1 - 1e-12)


@pytest.mark.decision("27-33")
def test_v11_scheduler_refuses_several_tiles(model):
    """G > 1 needs route_model: routed (the tiled scheduler); the flat v1.1 path refuses it."""
    with pytest.raises(NotImplementedError):
        estimate(build("toffoli"), load_hardware(APOLLO, G=4), model)
    res = estimate(build("toffoli"), load_hardware(APOLLO, G=4), replace(model, route_model="routed"))
    assert any(p.accepted for p in res.points)


def test_expected_mode_runs_once_and_reports_no_spread(model):
    res = estimate(build("toffoli"), load_hardware(HW_PATH), model)
    assert all(p.n_seeds == 1 and p.runtime_spread == {} for p in res.points)


def test_random_mode_is_reproducible_and_reports_spread(random_model):
    m = replace(random_model, n_seeds=8, scan_d=(5,), scan_F_T=(1,), scan_F_Y=(1,))
    a = estimate(build("t_ladder", n_t=12), load_hardware(HW_PATH), m).points[0]
    b = estimate(build("t_ladder", n_t=12), load_hardware(HW_PATH), m).points[0]
    assert a.runtime == b.runtime
    assert a.n_seeds == 8
    s = a.runtime_spread
    assert s["min"] <= s["median"] <= s["p90"] <= s["max"]
    assert s["min"] <= a.runtime <= s["max"]
    c = estimate(build("t_ladder", n_t=12), load_hardware(HW_PATH), replace(m, base_seed=100)).points[0]
    assert c.runtime != a.runtime


def test_random_s_corrections_near_half(model):
    """Random S corrections on a T ladder: roughly every other T gadget needs one."""
    m = replace(model, s_correction_policy="random", n_seeds=10,
                scan_d=(5,), scan_F_T=(2,), scan_F_Y=(2,))
    p = estimate(build("t_ladder", n_t=40), load_hardware(HW_PATH), m).points[0]
    assert 0.35 < p.n_S_corrections / p.n_T < 0.65


def test_mean_runtime_close_to_expected_for_t_serial_circuit(model, random_model):
    """Many T gates in series: the draws average out, so the mean runtime is near the expected one."""
    # the budget is lifted: a single run over budget is stopped early (decision 66), its runtime partial
    kw = dict(scan_d=(5,), scan_F_T=(1,), scan_F_Y=(1,), error_budget=1.0)
    hw = load_hardware(HW_PATH)
    exp = estimate(build("t_ladder", n_t=40), hw, replace(model, **kw)).points[0]
    rnd = estimate(build("t_ladder", n_t=40), hw, replace(random_model, n_seeds=10, **kw)).points[0]
    assert rnd.runtime == pytest.approx(exp.runtime, rel=0.15)


@pytest.mark.decision(72)
def test_erasures_raise_memory_error_by_the_factor():
    model = load_model(ROOT / "configs/model/default.yaml")
    lc = lower(build("ghz", n=6), 0.0, model.rotation_synthesis, model.measure_all_at_end)
    hw = gen4()

    def run(h):
        return schedule(lc, h, model, 3, 0, 0, make_factory(model.factory, h), YStateSupply(h),
                        DecoderModel.from_hardware(h), rng=random.Random(0))
    a, b = run(hw), run(replace(hw, p_erase=hw.p_2q))
    assert a.runtime == b.runtime and a.n_sweeps == b.n_sweeps                     # erasures change errors only
    assert b.P_mem == pytest.approx(a.P_mem * 2.0 ** 2, rel=1e-9)                   # F = (1 + 1)^2 at d = 3
