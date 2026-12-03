"""L1: factories.py, designs, phases, error rules, demand forecast and drawn attempts."""

import json
import sys
import warnings
from dataclasses import replace
import pytest
from conftest import ROOT
from ion_estimator.circuit import Circuit
from ion_estimator.config import load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import (FactoryChoice, YStateSupply, build_design, injection_error,
                                                prune_designs)
from ion_estimator.hardware import HardwareModel
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.qec import ions_per_patch, p_logical
from ion_estimator.scheduler import schedule
from ion_estimator.solver import estimate
from ion_estimator.tiled import schedule_tiled
import random
from conftest import HW_PATH, ROOT, with_hw
from ion_estimator.factories import (Demand, FactoryChoice, Ids, Supply, YStateSupply, build_design,
                                                make_factory, prune_designs, run_distance, y_design)
import statistics
from conftest import HW_PATH, ROOT
from ion_estimator.config import ConfigError, load_hardware, load_model
from ion_estimator.factories import Ids, Supply, build_design, geometric_attempts, y_design

INJ = {"design": "injection"}

def rounds_per_state(design, rng, n_states):
    """Rounds one unit works for each of ``n_states`` states, with nothing else in the way."""
    sup = Supply(design, 1, "T", rng, Ids(), jit=False)
    out, last = [], 0.0
    sup.order(0)
    while len(out) < n_states:
        sup.step()
        while sup.stock:
            sup.stock.pop()
            out.append(sup.units[0].active - last)
            last = sup.units[0].active
        sup.order(0)
    return out


@pytest.mark.decision(51)
def test_injection_error_follows_p_2q(hw, model):
    assert injection_error(hw, model.factory) == pytest.approx(hw.p_2q)
    assert injection_error(hw, replace(model.factory, c_inj=0.4)) == pytest.approx(0.4 * hw.p_2q)
    # 15-to-1 inputs start from the same value
    std = build_design({"design": "15to1"}, hw, replace(model.factory, c_inj=0.4), 7)
    assert std.e_inject == pytest.approx(0.4 * hw.p_2q)


@pytest.mark.decision(51)
def test_injection_design_is_one_patch_grown_to_d(hw, model):
    d = 7
    des = build_design(INJ, hw, model.factory, d)
    assert des.kind == "prep" and len(des.phases) == 1 and not des.phases[0].check
    ph = des.phases[0]
    assert ph.patch_ions == (ions_per_patch(d),) and ph.dist == d and ph.rounds == model.factory.growth_rounds
    patch = ph.rounds * p_logical(hw.p_2q, d, hw.A, hw.p_th)
    assert des.p_out_nom == pytest.approx(hw.p_2q + patch, rel=1e-12)
    assert des.peak_ions == ions_per_patch(d) and des.lead == ph.rounds


@pytest.mark.decision("35-49")
def test_wan_15_to_1_phases(hw, model):
    std = build_design({"design": "15to1"}, hw, model.factory, 7)
    assert [ph.name for ph in std.phases][:6] == ["encode1", "encode2", "encode3", "encode4", "consume", "measure"]
    encode, consume, measure = std.phases[0], std.phases[4], std.phases[5]
    assert len(encode.patch_ions) == 16 and consume.inputs == 15
    assert all(ph.pairs and ph.rounds == 3 for ph in std.phases[:4])   # four CNOT layers, three rounds each
    assert sum(ph.rounds for ph in std.phases[:5]) == 15
    assert measure.rounds == 3 and len(measure.patch_ions) == 16
    y_read = std.phases[6]                                   # the Y-basis readout replaces the conditional S:
    assert y_read.rounds == encode.dist // 2 + 2             # only the patches that need it, and the output, stay
    assert len(y_read.patch_ions) == 9 and y_read.check
    shrink = build_design({"design": "15to1_shrink"}, hw, model.factory, 7)
    assert sum(ph.rounds for ph in shrink.phases if ph.in_attempt) == 15
    assert all(ph.inputs == 0 for ph in shrink.phases) and shrink.e_in_fixed == model.factory.c_inj * hw.p_2q


@pytest.mark.decision("35-49")
def test_distillation_error_rule(hw, model):
    """error ≈ 35·e_in³ + c_out/16 × the 16 patches' p_L over the rounds run; c_out scales the patch part."""
    d = 7
    full = build_design({"design": "15to1_shrink"}, hw, model.factory, d)
    half = build_design({"design": "15to1_shrink"}, hw, replace(model.factory, c_out=8.0), d)
    d_f = full.phases[0].dist
    patch = 16 * 15 * p_logical(hw.p_2q, d_f, hw.A, hw.p_th)
    assert full.p_out_nom == pytest.approx(35 * (model.factory.c_inj * hw.p_2q) ** 3 + patch, rel=1e-9)
    if half.phases[0].dist == d_f:
        assert half.p_out_nom == pytest.approx(35 * (model.factory.c_inj * hw.p_2q) ** 3 + patch / 2, rel=1e-9)


@pytest.mark.decision("35-49")
def test_run_distance_rule(hw):
    """The smallest distance whose patch errors stay below the inherited input error, at most d."""
    assert run_distance(hw, 15, e_in=0.3, rounds=18, weight=1.0) == 3       # bad inputs: no use going bigger
    assert run_distance(hw, 7, e_in=1e-9, rounds=18, weight=1.0) == 7       # capped at the data distance
    assert run_distance(hw, 9, e_in=1e-9, rounds=18, weight=1.0, override=5) == 5


@pytest.mark.decision("35-49")
def test_demand_forecast_counts_what_is_in_reach():
    lc = lower(build("t_ladder", n_t=5), 0.0, "ross_selinger")
    chain = {}
    for op in lc.ops:
        for p in op.patches:
            chain.setdefault(p, []).append(op.id)
    dem = Demand(lc.ops, chain)
    ptr = {p: 0 for p in chain}
    assert dem.count("T", ptr, 0) == 0               # the INIT comes first
    counts = [dem.count("T", ptr, L) for L in range(40)]
    assert counts == sorted(counts) and counts[1] == 1      # one operation per patch per sweep
    assert dem.count("T", ptr, 100) == 5
    ptr[0] = 2                                       # INIT and the first T have run
    assert dem.count("T", ptr, 100) == 4


@pytest.mark.parametrize("p", [1.0, 2 / 3, 0.25, 0.01])
def test_geometric_mean_is_one_over_p(p):
    rng = random.Random(1)
    draws = [geometric_attempts(rng, p) for _ in range(20000)]
    assert min(draws) >= 1
    assert statistics.mean(draws) == pytest.approx(1 / p, rel=0.05)


@pytest.mark.parametrize("variant,cd", [("sahay", 3), ("gsj", 3)])
def test_drawn_cultivation_rounds_average_to_the_lead_time(hw, model, variant, cd):
    des = build_design({"design": "cultivation", "variant": variant, "check_distance": cd}, hw, model.factory, 5)
    draws = rounds_per_state(des, random.Random(2), 4000)
    assert min(draws) == pytest.approx(4.0 + 5.0)        # one attempt, then the escape
    assert statistics.mean(draws) == pytest.approx(des.lead, rel=0.05)


def test_expected_mode_takes_the_mean_time(hw, model):
    des = build_design({"design": "cultivation", "variant": "gsj", "check_distance": 3}, hw, model.factory, 5)
    assert des.lead == pytest.approx(4.0 * 4.0 + 5.0)    # 4 attempts of 4 rounds, 5 escape rounds
    assert rounds_per_state(des, None, 3) == pytest.approx([des.lead] * 3)
    y = y_design(hw, 7)
    assert y.lead == 5.0 and y.p_nom == 1.0              # deterministic: no check
