"""L3: floors every schedule must respect."""

import math
from dataclasses import replace
import pytest
from conftest import with_hw
from ion_estimator.circuit import Circuit
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import YStateSupply, make_factory
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.scheduler import schedule
from ion_estimator.solver import evaluate_point, pareto
import random
import statistics
from conftest import HW_PATH, ROOT
from ion_estimator.config import ConfigError, load_hardware, load_model
from ion_estimator.factories import Ids, Supply, build_design, geometric_attempts, y_design
from ion_estimator.solver import estimate
from collections import Counter
from conftest import ROOT
from ion_estimator.config import load_hardware, load_model
from ion_estimator.hardware import HardwareModel
from ion_estimator.layout import (build_chip, queue_time, ring_slots, rings_for, route_time,
                                             t_cross, t_interval, tile_grid)
from ion_estimator.lowering import LogicalOp
from ion_estimator.placement import (cnot_pairs, cross_tile_cnots, greedy_placement, may_stay,
                                                traveller)
from ion_estimator.solver import estimate, evaluate_point

def run_circuit(circ, hw, model, d=3, F_T=1, F_Y=1, trace=False):
    lc = lower(circ, model.error_budget / 3, model.rotation_synthesis, model.measure_all_at_end)
    return schedule(lc, hw, model, d, F_T, F_Y, make_factory(model.factory, hw), YStateSupply(hw),
                    DecoderModel.from_hardware(hw), record_trace=trace)

APOLLO = ROOT / "configs/hardware/old_configs/qccd_2029_apollo_roadmap.yaml"


@pytest.mark.parametrize("name,kw", [("toffoli", {}), ("cuccaro_adder", {"n": 2}),
                                      ("qft", {"n": 3}), ("ghz", {"n": 5})])
def test_runtime_never_below_lower_bound(hw, model, name, kw):
    sr = run_circuit(build(name, **kw), hw, model, F_T=2, F_Y=2)
    assert sr.feasible
    assert sr.runtime >= sr.lower_bound["bound"] * (1 - 1e-12)


@pytest.mark.parametrize("name,kw", [("toffoli", {}), ("parallel_t", {"n": 4, "layers": 3}),
                                     ("cuccaro_adder", {"n": 2})])
def test_random_runs_never_beat_their_lower_bound(random_model, name, kw):
    m = replace(random_model, n_seeds=5, scan_d=(3, 5), scan_F_T=(1, 3), scan_F_Y=(1,))
    res = estimate(build(name, **kw), load_hardware(HW_PATH), m)
    assert not any("INTERNAL" in r for p in res.points for r in p.reasons)


@pytest.mark.parametrize("model_name,G,circ,c", [("tiled", 4, "cuccaro_adder", 4), ("tiled", "max", "cuccaro_adder", 4),
                                                ("tiled_factory_tiles", 4, "cuccaro_adder", 4),
                                                ("tiled_distillation_factory_tiles", 4, "toffoli", "patch")])
@pytest.mark.decision("27-33")
def test_tiled_runs_respect_lower_bounds(model_name, G, circ, c):
    m = replace(load_model(ROOT / f"configs/model/{model_name}.yaml"), scan_d=(3, 5), scan_F_T=(1, 2), scan_F_Y=(1,))
    res = estimate(build(circ, **({"n": 2} if circ == "cuccaro_adder" else {})),
                   load_hardware(APOLLO, G=G, crystal_ions=c), m)
    assert not any("INTERNAL" in r for p in res.points for r in p.reasons)
    assert any(p.accepted for p in res.points)
