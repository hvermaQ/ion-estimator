"""L1: hardware.py timing formulas and the generation files (layout.crystals too)."""

import math
import pytest
from conftest import with_hw
from ion_estimator.qec import (
    ions_per_patch, p_logical, p_th_eff, round_gate_count, round_schedule, stabilizers,
)
from dataclasses import replace
from conftest import ROOT
from ion_estimator.config import ConfigError, hardware_variants, load_hardware, load_model
from ion_estimator.hardware import HardwareModel
from ion_estimator.library import build
from ion_estimator.qec import ions_per_patch
from ion_estimator.solver import estimate
import csv
import gzip
import json
import sys
import warnings
import yaml
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import FactoryChoice, YStateSupply
from ion_estimator.lowering import lower
from ion_estimator.report import POINT_COLUMNS, write_job
from ion_estimator.scheduler import QubitProfile
from ion_estimator.solver import DEFAULT_TILES, PointResult, estimate, pareto, tile_counts
from ion_estimator.tiled import schedule_tiled
import random
import shutil
from ion_estimator.erasure import (ErasureTable, erasure_factor, load_erasure_table, loss_overheads,
                                              poisson_quantile)
from ion_estimator.factories import YStateSupply, make_factory
from ion_estimator.fits import link
from ion_estimator.scheduler import schedule

APOLLO = ROOT / "configs/hardware/old_configs/qccd_2029_apollo_roadmap.yaml"

GEN = {n: ROOT / f"configs/hardware/gen{n}.yaml" for n in range(7)}

TIMES = ("t_1q", "t_2q", "t_reposition", "t_measure", "t_reset", "t_hop", "t_split", "t_merge",
         "t_junction_in", "t_junction_out", "t_cool")

HELD = ("N_max", "A", "p_th", "alpha_dec", "beta_dec", "t_comm", "t_compute")

def gen4():
    return HardwareModel.from_config(load_hardware(hardware_path("gen4")))


def test_visit_time_formula(hw):
    d, n = 3, 4
    base = hw.visit_time(d, n)
    expected = (hw.t_load(d, n) + hw.t_cool + 2 * hw.t_1q + 4 * (hw.t_2q + hw.t_reposition)
                + hw.t_measure + hw.t_reset)
    assert base == pytest.approx(expected)
    assert hw.visit_time(d, n, extra_2q_layers=1) - base == pytest.approx(hw.t_layer)
    assert hw.visit_time(d, n, extra_1q_layers=1) - base == pytest.approx(hw.t_1q)
    assert hw.visit_time(d, n, helper_readout=True) - base == pytest.approx(hw.t_measure)


def test_transport_grows_with_distance_and_machine_size(hw):
    assert hw.t_load(5, 10) > hw.t_load(3, 10)
    assert hw.t_load(3, 40) > hw.t_load(3, 10)
    per_ion = with_hw(hw, crystal_ions=1)
    assert per_ion.t_load(3, 10) > hw.t_load(3, 10)
    hops = hw.t_hop * 3 * math.sqrt(10)
    per_trip = hw.t_split + hw.t_merge + hw.junctions_per_trip * (hw.t_junction_in + hw.t_junction_out)
    assert hw.t_load(3, 10) == pytest.approx(2 * (hops + per_trip))


@pytest.mark.decision("27-33")
@pytest.mark.parametrize("c,d,expected", [(None, 5, 1), (4, 5, 13), (2, 5, 25), (1, 3, 17)])
def test_crystals_per_patch(c, d, expected):
    hw = HardwareModel.from_config(load_hardware(APOLLO, crystal_ions="patch" if c is None else c))
    assert hw.crystals(d) == expected == (1 if c is None else math.ceil(ions_per_patch(d) / c))


@pytest.mark.decision("52-63")
def test_generations_follow_the_rules():
    g0 = load_hardware(GEN[0])
    assert g0.values["S"] == 16 and g0.values["p_2q"] == pytest.approx(7.9e-4) and g0.crystal_ions == 2
    for n in range(7):
        g = load_hardware(GEN[n])
        assert (g.name, g.generation, g.G) == (f"gen{n}", n, 1)
        assert g.values["S"] == 16 * 2 ** n                                   # zone doubles
        assert g.values["p_2q"] == pytest.approx(7.9e-4 / 2 ** n, rel=1e-3)   # two-qubit error halves
        for key in TIMES:                                                     # times halve every two generations
            assert g.values[key] == pytest.approx(g0.values[key] * 2 ** (-n / 2), rel=1e-3), key
        for key in HELD:
            assert g.values[key] == g0.values[key], key
        assert g.values["p_1q"] == pytest.approx(2.5e-5 / 2 ** n, rel=1e-3)   # decision 67: halves like p_2q
        assert g.values["T2"] == pytest.approx(110 * 2 ** (n / 3), rel=1e-3)  # decision 67: doubles every three
        assert g.values["p_1q"] < g.values["p_2q"]                            # never the unphysical ordering
        assert g.crystal_ions == 2 * 2 ** (n // 2)                            # 2, 2, 4, 4, 8, 8, 16


@pytest.mark.decision("52-63")
def test_generation_files_carry_no_brackets_and_no_vendor_names():
    for n in range(7):
        text = GEN[n].read_text()
        data = yaml.safe_load(text)
        assert set(data["layout"]) == {"crystal_ions"} and not isinstance(data["layout"]["crystal_ions"]["value"], list)
        assert "p_inject" not in data["gates"]
        low = text.lower()
        assert not any(w in low for w in ("apollo", "sol ", "ionq", "quantinuum"))
        if n:
            assert "rule 53" in data["machine"]["S"]["source"] and "rule 56" in data["layout"]["crystal_ions"]["source"]


@pytest.mark.decision("52-63")
def test_two_patches_fit_from_the_generation_the_rules_give():
    fits = {}
    for n in range(7):
        S = load_hardware(GEN[n]).values["S"]
        ds = [d for d in range(3, 17, 2) if 2 * (2 * d * d - 1) <= S]
        fits[n] = max(ds) if ds else None
    assert fits == {0: None, 1: None, 2: 3, 3: 5, 4: 7, 5: 11, 6: 15}


@pytest.mark.decision("52-63")
def test_old_files_are_still_found_by_name():
    assert hardware_path("gen3").resolve() == GEN[3].resolve()     # configs/ is a link into the package
    assert hardware_path("qccd_2029_apollo_roadmap").parent.name == "old_configs"
    with pytest.raises(ConfigError):
        hardware_path("no_such_machine")


@pytest.mark.decision(72)
def test_generation_files_have_no_loss():
    hw = gen4()
    assert (hw.p_erase, hw.loss_rate, hw.t_reload, hw.t_leak_detect) == (0.0, 0.0, 0.0, 0.0)
    assert loss_overheads(hw, 1.0, 100.0, 1, hw.gate_time()) == {}
