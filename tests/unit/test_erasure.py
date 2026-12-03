"""L1: erasure.py, the erasure factor, the Poisson reservoir and the loss overheads (decision 72)."""

import math
import random
import shutil
from dataclasses import replace
import pytest
from conftest import ROOT
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.erasure import (ErasureTable, erasure_factor, load_erasure_table, loss_overheads,
                                              poisson_quantile)
from ion_estimator.factories import YStateSupply, make_factory
from ion_estimator.fits import link
from ion_estimator.hardware import HardwareModel
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.scheduler import schedule

def gen4():
    return HardwareModel.from_config(load_hardware(hardware_path("gen4")))


@pytest.mark.decision(72)
def test_factor_assumed_is_erasures_as_unknown_errors():
    assert erasure_factor(0.0, 1e-4, 5) == 1.0
    assert erasure_factor(1e-4, 1e-4, 5) == pytest.approx(2.0 ** 3)                 # (1 + x)^((d+1)/2)
    assert erasure_factor(5e-5, 1e-4, -3) == pytest.approx(1.5 ** 2)                # idle-only phases: |d|


@pytest.mark.decision(72)
def test_factor_table_interpolates_and_refuses_outside(tmp_path):
    (tmp_path / "erasure_gen4.yaml").write_text(
        "distances:\n  5:\n    x: [0.0, 0.1, 1.0]\n    factor: [1.0, 1.2, 3.0]\n")
    t = load_erasure_table(tmp_path, "gen4")
    assert t.factor(0.55, 5) == pytest.approx(2.1)
    assert t.factor(0.0, 5) == 1.0
    with pytest.raises(ConfigError):
        t.factor(2.0, 5)                                                            # outside the table
    with pytest.raises(ConfigError):
        t.factor(0.5, 7)                                                            # distance missing
    with pytest.raises(ConfigError):
        load_erasure_table(tmp_path, "gen3")


@pytest.mark.decision(72)
def test_poisson_quantile():
    assert poisson_quantile(0.0) == 0
    k = poisson_quantile(2.0, 1e-3)
    tail = lambda k: 1 - sum(math.exp(-2.0) * 2.0 ** i / math.factorial(i) for i in range(k + 1))  # noqa: E731
    assert tail(k) < 1e-3 <= tail(k - 1)
    big = poisson_quantile(1e4, 1e-3)
    assert 1e4 + 3.0 * 100 < big < 1e4 + 3.3 * 100                                  # z(1e-3) = 3.09


@pytest.mark.decision(72)
def test_loss_overheads_bracket_and_reservoir():
    hw = replace(gen4(), loss_rate=1e-3, t_reload=2e-3)
    o = loss_overheads(hw, runtime=10.0, avg_ions=500.0, tiles=4, t_round=hw.gate_time())
    assert o["expected_losses"] == pytest.approx(5.0)                               # λ · N · T
    assert o["runtime_min"] == 10.0 and o["runtime_max"] == pytest.approx(10.0 + 5.0 * 2e-3)
    assert o["reservoir_per_tile"] == poisson_quantile(5.0 / 4) and o["reservoir_ions"] == 4 * o["reservoir_per_tile"]
    assert o["t_reload_over_t_round"] == pytest.approx(2e-3 / hw.gate_time())
