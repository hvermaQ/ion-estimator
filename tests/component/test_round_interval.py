"""L2: the tuned round interval at work in both schedulers (decision 71)."""

import random
import shutil
from dataclasses import fields, replace
import pytest
from conftest import ROOT
from ion_estimator import intervals
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import YStateSupply, make_factory
from ion_estimator.fits import link
from ion_estimator.hardware import HardwareModel
from ion_estimator.intervals import (IntervalCurve, IntervalTable, assumed_tau_star, check_distances,
                                                load_interval_table)
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.scheduler import schedule
from ion_estimator.tiled import schedule_tiled
from helpers import HW

def run_lc(fn, lc, hw, model, d=3, F_T=0, F_Y=0, **kw):
    """One schedule (GHZ needs no factories, hence F_T = F_Y = 0)."""
    factory, ysup, dec = make_factory(model.factory, hw), YStateSupply(hw), DecoderModel.from_hardware(hw)
    return fn(lc, hw, model, d, F_T, F_Y, factory, ysup, dec, rng=random.Random(0), **kw)

def gen4_flat():
    return HardwareModel.from_config(load_hardware(hardware_path("gen4")))

def ghz_lc(model, n=8):
    return lower(build("ghz", n=n), 0.0, model.rotation_synthesis, model.measure_all_at_end)

WAITS = (0.0, 1e-3, 5e-3, 2e-2, 1e-1)

RATIOS = (1.0, 0.97, 1.3, 2.5, 9.0)          # 0.97: a short-wait point measured below 1 (sampling noise)

def table(tau=0.01, ds=(3, 5)) -> IntervalTable:
    return IntervalTable("test", "interval_test.yaml", {d: IntervalCurve(tau, WAITS, RATIOS) for d in ds})


@pytest.mark.decision(71)
def test_idle_patches_skip_and_memory_error_falls():
    """GHZ: later patches wait for the CNOT chain. Assumed + tuned at gen4 (τ* = 11 ms at d = 3, sweeps of
    a few ms): rounds are skipped and P_mem falls (without refresh, so the gates are not delayed)."""
    model = load_model(ROOT / "configs/model/default.yaml")
    hw = gen4_flat()
    lc = ghz_lc(model)
    every = run_lc(schedule, lc, hw, model)
    tuned = run_lc(schedule, lc, hw, replace(model, round_interval="tuned", round_interval_refresh=False))
    assert every.feasible and tuned.feasible
    assert every.interval == {} and tuned.interval["values"] == "assumed"
    assert tuned.interval["rounds_skipped"] > 0 and tuned.interval["refresh_waits"] == 0
    assert tuned.P_mem < every.P_mem


@pytest.mark.decision(71)
def test_refresh_delays_gates_on_patches_that_skipped():
    model = replace(load_model(ROOT / "configs/model/default.yaml"), round_interval="tuned")
    hw = gen4_flat()
    lc = ghz_lc(model)
    on = run_lc(schedule, lc, hw, model)
    off = run_lc(schedule, lc, hw, replace(model, round_interval_refresh=False))
    assert on.interval["refresh_waits"] > 0 and off.interval["refresh_waits"] == 0
    assert "refresh" in on.bottleneck_shares and on.n_sweeps >= off.n_sweeps


@pytest.mark.decision(71)
def test_simulated_charge_uses_the_table():
    model = replace(load_model(ROOT / "configs/model/default.yaml"), round_interval="tuned",
                    interval_table=table())
    hw = gen4_flat()
    r = run_lc(schedule, ghz_lc(model), hw, model)
    assert r.feasible and r.interval["values"] == "simulated" and r.interval["tau_star"] == 0.01
    assert r.interval["rounds_skipped"] > 0


@pytest.mark.decision(71)
def test_tiled_tuned_reports_cycles():
    model = replace(load_model(ROOT / "configs/model/tiled.yaml"), round_interval="tuned", interval_table=table())
    hw = HardwareModel.from_config(load_hardware(HW["qccd_2029_apollo_roadmap"], G=4, crystal_ions=2))
    r = run_lc(schedule_tiled, ghz_lc(model), hw, model)
    assert r.feasible
    assert len(r.interval["cycles_saved_per_tile"]) == len(r.tile_wait_cycles) == r.layout["G"]
    assert r.interval["visits_saved"] == sum(r.interval["cycles_saved_per_tile"])


@pytest.mark.decision(71)
def test_tiled_every_sweep_counts_waiting_cycles():
    model = load_model(ROOT / "configs/model/tiled.yaml")
    hw = HardwareModel.from_config(load_hardware(HW["qccd_2029_apollo_roadmap"], G=4, crystal_ions=2))
    r = run_lc(schedule_tiled, ghz_lc(model), hw, model)
    assert r.interval == {} and len(r.tile_wait_cycles) == r.layout["G"] and min(r.tile_wait_cycles) >= 0
