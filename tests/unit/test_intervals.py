"""L1: intervals.py, the assumed tau* and the simulated interval table (decision 71)."""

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

WAITS = (0.0, 1e-3, 5e-3, 2e-2, 1e-1)

RATIOS = (1.0, 0.97, 1.3, 2.5, 9.0)          # 0.97: a short-wait point measured below 1 (sampling noise)

def write_table(path, ds=(3, 5), tau=0.01):
    lines = ["distances:"]
    for d in ds:
        lines += [f"  {d}:", f"    tau_star: {tau}", f"    waits: {list(WAITS)}", f"    ratio: {list(RATIOS)}"]
    path.write_text("\n".join(lines) + "\n")


@pytest.mark.decision(71)
def test_assumed_tau_star_matches_the_gen4_example():
    """71a: gen4 gives 11.2 / 5.0 / 2.9 / 1.9 ms at d = 3 / 5 / 7 / 9 with t = gate_time()."""
    hw = HardwareModel.from_config(load_hardware(hardware_path("gen4")))
    got = [assumed_tau_star(hw.T2, hw.p_2q, d, hw.gate_time()) for d in (3, 5, 7, 9)]
    assert got == pytest.approx([11.2e-3, 5.0e-3, 2.9e-3, 1.9e-3], rel=0.02)


@pytest.mark.decision(71)
def test_assumed_tau_star_none_when_waiting_never_pays():
    assert assumed_tau_star(T2=1.0, p_2q=1e-4, d=5, t_round=1e-3) is None


@pytest.mark.decision(71)
def test_ratio_interpolates_floors_and_stops_at_the_last_wait():
    c = IntervalCurve(0.01, WAITS, RATIOS)
    assert c.ratio(0.0) == (1.0, False)
    assert c.ratio(1e-3) == (1.0, False)                         # 0.97 measured: floored at 1 (71j)
    r, past = c.ratio(1e-2)                                      # between 5 ms (1.3) and 20 ms (2.5)
    assert r == pytest.approx(1.3 + 1.2 * 5 / 15) and not past
    assert c.ratio(0.1) == (9.0, False)
    assert c.ratio(5.0) == (9.0, True)                           # past the table: the last ratio, counted (71i)


@pytest.mark.decision(71)
def test_load_table_and_distance_check(tmp_path):
    write_table(tmp_path / "interval_gen3.yaml")
    t = load_interval_table(tmp_path, "gen3")
    assert set(t.curves) == {3, 5} and t.curves[5].tau_star == 0.01 and t.curves[3].ratios == RATIOS
    check_distances(t, [3, 5])
    with pytest.raises(ConfigError, match="d = 7"):
        check_distances(t, [3, 5, 7])                            # 71h: a scanned d missing refuses to run
    with pytest.raises(ConfigError):
        load_interval_table(tmp_path, "gen4")                    # no file: an error, never assumed values


@pytest.mark.decision(71)
def test_table_with_bad_waits_rejected(tmp_path):
    (tmp_path / "interval_gen3.yaml").write_text("distances:\n  3:\n    tau_star: 0.01\n"
                                                 "    waits: [0.001, 0.002]\n    ratio: [1.0, 1.1]\n")
    with pytest.raises(ConfigError):
        load_interval_table(tmp_path, "gen3")
