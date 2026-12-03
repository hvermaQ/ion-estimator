"""L1: config.py, loading and validating hardware and model files."""

import math
from dataclasses import replace
import pytest
from conftest import ROOT
from ion_estimator.config import ConfigError, hardware_variants, load_hardware, load_model
from ion_estimator.hardware import HardwareModel
from ion_estimator.library import build
from ion_estimator.qec import ions_per_patch
from ion_estimator.solver import estimate
from conftest import HW_PATH
from ion_estimator.config import ConfigError, load_hardware, load_model
from ion_estimator.lowering import lower
from ion_estimator.solver import budget_shares, estimate, evaluate_point, synthesis_totals
import json
import sys
import warnings
from ion_estimator.circuit import Circuit
from ion_estimator.config import load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import (FactoryChoice, YStateSupply, build_design, injection_error,
                                                prune_designs)
from ion_estimator.qec import ions_per_patch, p_logical
from ion_estimator.scheduler import schedule
from ion_estimator.tiled import schedule_tiled
import random
import statistics
from conftest import HW_PATH, ROOT
from ion_estimator.factories import Ids, Supply, build_design, geometric_attempts, y_design
import csv
import gzip
import yaml
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.factories import FactoryChoice, YStateSupply
from ion_estimator.report import POINT_COLUMNS, write_job
from ion_estimator.scheduler import QubitProfile
from ion_estimator.solver import DEFAULT_TILES, PointResult, estimate, pareto, tile_counts
from ion_estimator.fits import apply_fits, link, memory_fit
from ion_estimator.report import header, summary_text
import shutil
from dataclasses import fields, replace
from ion_estimator import intervals
from ion_estimator.factories import YStateSupply, make_factory
from ion_estimator.fits import link
from ion_estimator.intervals import (IntervalCurve, IntervalTable, assumed_tau_star, check_distances,
                                                load_interval_table)
from ion_estimator.erasure import (ErasureTable, erasure_factor, load_erasure_table, loss_overheads,
                                              poisson_quantile)

APOLLO = ROOT / "configs/hardware/old_configs/qccd_2029_apollo_roadmap.yaml"

GEN2 = ROOT / "configs/hardware/gen2.yaml"

def gen4():
    return HardwareModel.from_config(load_hardware(hardware_path("gen4")))


@pytest.mark.decision("27-33")
def test_plain_load_is_the_v11_reference():
    hw = load_hardware(APOLLO)
    assert (hw.G, hw.crystal_ions, hw.name) == (1, None, "qccd_2029_apollo_roadmap")
    assert hw.G_bracket == (1, 4, 16, "max")
    assert hw.crystal_bracket == (2, 4)
    assert hw.params["G"].provenance == "chosen"


@pytest.mark.decision("27-33")
def test_variants_expand_the_brackets_with_the_reference_first():
    vs = hardware_variants(APOLLO)
    tags = [v.name.split("__")[1] for v in vs]
    assert tags[0] == "G1_cpatch"
    assert len(vs) == 1 + 4 * 2 and len(set(tags)) == len(tags)
    assert {(v.G, v.crystal_ions) for v in vs[1:]} == {(g, c) for g in (1, 4, 16, "max") for c in (2, 4)}
    assert all(v.values == vs[0].values for v in vs)          # only the layout differs


@pytest.mark.decision("27-33")
def test_explicit_variant_and_validation():
    hw = load_hardware(APOLLO, G="max", crystal_ions=4)
    assert (hw.G, hw.crystal_ions, hw.name) == ("max", 4, "qccd_2029_apollo_roadmap__Gmax_c4")
    for bad in (0, 2.5, "big"):
        with pytest.raises(ConfigError):
            load_hardware(APOLLO, G=bad)
    with pytest.raises(ConfigError):
        load_hardware(APOLLO, crystal_ions=0)


@pytest.mark.decision("27-33")
def test_legacy_transport_scaling_still_loads(tmp_path):
    text = APOLLO.read_text()
    start = text.index("layout:")
    end = text.index("\ngates:")
    legacy = text[:start] + text[end + 1:]                    # no layout block
    legacy = legacy.replace("  t_cool:", "  transport_scaling: per_ion\n  t_cool:", 1)
    f = tmp_path / "legacy.yaml"
    f.write_text(legacy)
    hw_cfg = load_hardware(f)
    assert (hw_cfg.G, hw_cfg.crystal_ions) == (1, 1)
    hw = HardwareModel.from_config(hw_cfg)
    per_trip = hw.t_split + hw.t_merge + hw.junctions_per_trip * (hw.t_junction_in + hw.t_junction_out)
    hops = hw.t_hop * 3 * math.sqrt(10)
    assert hw.t_load(3, 10) == pytest.approx(2 * (hops + per_trip * ions_per_patch(3)))   # old per_ion


@pytest.mark.decision("27-33")
def test_model_layout_options(tmp_path):
    m = load_model(ROOT / "configs/model/default.yaml")
    assert (m.route_model, m.helper_placement, m.placement_window, m.scan_factory_tiles) == \
        ("flat", "per_tile", None, (1, 2))
    text = (ROOT / "configs/model/default.yaml").read_text()
    f = tmp_path / "m.yaml"
    f.write_text(text.replace("placement_window: all", "placement_window: 500"))
    assert load_model(f).placement_window == 500
    f.write_text(text.replace("route_model: flat", "route_model: teleport"))
    with pytest.raises(ConfigError):
        load_model(f)


@pytest.mark.decision(37, 48)
def test_budget_split_key_is_refused(tmp_path):
    from conftest import ROOT
    text = (ROOT / "configs/model/default.yaml").read_text()
    bad = tmp_path / "old.yaml"
    bad.write_text(text + "\nbudget_split: [0.3, 0.3, 0.4]\n")
    with pytest.raises(ConfigError):
        load_model(bad)


@pytest.mark.decision(51)
def test_hardware_p_inject_is_ignored_with_a_warning(tmp_path):
    text = APOLLO.read_text().replace("  p_2q:", '  p_inject: {value: 1.0e-9, unit: "", provenance: chosen, source: ""}\n  p_2q:', 1)
    path = tmp_path / "old.yaml"
    path.write_text(text)
    with pytest.warns(UserWarning, match="p_inject is ignored"):
        cfg = load_hardware(path)
    assert "p_inject" not in cfg.values


def test_bad_policy_rejected(tmp_path):
    text = (ROOT / "configs/model/default.yaml").read_text()
    bad = tmp_path / "bad.yaml"
    bad.write_text(text.replace("factory_output: expected", "factory_output: sometimes"))
    with pytest.raises(ConfigError):
        load_model(bad)


@pytest.mark.decision("52-63")
def test_zone_size_scan_is_gone(tmp_path):
    text = (ROOT / "configs/model/default.yaml").read_text().replace("scan:\n", "scan:\n  zone_patches: [2, all]\n", 1)
    path = tmp_path / "m.yaml"
    path.write_text(text)
    with pytest.raises(ConfigError, match="zone_patches is gone"):
        load_model(path)


@pytest.mark.decision(68)
def test_a_config_file_cannot_claim_a_fitted_value(tmp_path):
    text = GEN2.read_text().replace('A:                 {value: 0.03, unit: "", provenance: chosen',
                                    'A:                 {value: 0.03, unit: "", provenance: fitted')
    assert "provenance: fitted" in text
    f = tmp_path / "gen2.yaml"
    f.write_text(text)
    with pytest.raises(ConfigError):
        load_hardware(f)


@pytest.mark.decision(71)
def test_model_keys_and_tuned_twin():
    a = load_model(ROOT / "configs/model/roadmap.yaml")
    b = load_model(ROOT / "configs/model/roadmap_tuned.yaml")
    assert (a.round_interval, b.round_interval) == ("every_sweep", "tuned")
    assert a.round_interval_patches == b.round_interval_patches == "data" and a.round_interval_refresh is True
    # the twin differs in its name and round interval only (decision 71k compares the two batches)
    differ = {f.name for f in fields(a) if f.name != "params" and getattr(a, f.name) != getattr(b, f.name)}
    assert differ == {"name", "round_interval"}


@pytest.mark.decision(71)
def test_default_model_is_every_sweep():
    assert load_model(ROOT / "configs/model/default.yaml").round_interval == "every_sweep"


@pytest.mark.parametrize("line", ["round_interval: weekly", "round_interval_patches: all",
                                  "round_interval_refresh: maybe"])
@pytest.mark.decision(71)
def test_bad_values_rejected(tmp_path, line):
    p = tmp_path / "m.yaml"
    p.write_text((ROOT / "configs/model/default.yaml").read_text() + "\n" + line + "\n")
    with pytest.raises(ConfigError):
        load_model(p)


@pytest.mark.decision(72)
def test_loss_section_and_rate_units(tmp_path):
    text = (hardware_path("gen4")).read_text()
    text += ("\nloss:\n  p_erase: {value: 1.0e-5, unit: \"\", provenance: chosen, source: test}\n"
             "  loss_rate: {value: 3.6, unit: \"1/h\", provenance: chosen, source: test}\n"
             "  t_reload: {value: 2, unit: ms, provenance: chosen, source: test}\n"
             "  t_leak_detect: {value: 50, unit: us, provenance: chosen, source: test}\n")
    p = tmp_path / "gen4_loss.yaml"
    p.write_text(text)
    hw = HardwareModel.from_config(load_hardware(p))
    assert hw.p_erase == 1e-5 and hw.loss_rate == pytest.approx(1e-3) and hw.t_reload == pytest.approx(2e-3)
    assert hw.t_leak_detect == pytest.approx(50e-6)
    dec0, dec1 = DecoderModel.from_hardware(gen4()), DecoderModel.from_hardware(hw)
    assert dec1.t_reaction(5, 3) - dec0.t_reaction(5, 3) == pytest.approx(50e-6)     # leakage latency (item 4)
