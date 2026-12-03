"""L3: better hardware must not give a worse result (with the known exceptions)."""

import math
import warnings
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
from collections import Counter
from conftest import ROOT
from ion_estimator.config import hardware_path, load_hardware, load_model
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

def hw_of(G=1, c="patch", **kw):
    hw = HardwareModel.from_config(load_hardware(APOLLO, G=G, crystal_ions=c))
    return replace(hw, **kw) if kw else hw


def test_larger_T2_never_raises_memory_error(hw, model):
    circ = build("toffoli")
    errs = [run_circuit(circ, with_hw(hw, T2=t2), model).P_mem for t2 in (0.5, 5.0, 50.0)]
    assert errs[0] >= errs[1] >= errs[2]


def test_larger_zone_never_lengthens_the_run(hw, model):
    circ = build("cuccaro_adder", n=2)
    small = run_circuit(circ, with_hw(hw, S=40), model)       # 2 patches of d=3 per visit
    large = run_circuit(circ, with_hw(hw, S=400), model)
    assert small.feasible and large.feasible
    assert large.max_t_sweep <= small.max_t_sweep + 1e-15
    assert large.runtime <= small.runtime + 1e-15


@pytest.mark.decision("27-33")
def test_more_crystals_never_faster(tiled):
    lc_hw = [(c, load_hardware(APOLLO, G=1, crystal_ions=c)) for c in ("patch", 4, 2)]
    m = replace(tiled, scan_d=(5,), scan_F_T=(2,), scan_F_Y=(1,))
    times = [estimate(build("cuccaro_adder", n=2), hw, m).points[0].runtime for _, hw in lc_hw]
    assert times[0] <= times[1] <= times[2]


@pytest.mark.decision("27-33")
def test_without_transport_more_tiles_never_slower(tiled):
    """With free transport, splitting a busy circuit over tiles can only shorten its sweeps."""
    zero = dict(t_hop=0.0, t_split=0.0, t_merge=0.0, t_junction_in=0.0, t_junction_out=0.0)
    from ion_estimator.lowering import lower
    lc = lower(build("ghz", n=10), 1e-3, tiled.rotation_synthesis, tiled.measure_all_at_end)
    m = replace(tiled, scan_d=(5,))
    r1 = evaluate_point(lc, hw_of(G=1, **zero), m, 5, 0, 0)
    r4 = evaluate_point(lc, hw_of(G=4, **zero), m, 5, 0, 0)
    assert r4.runtime <= r1.runtime * (1 + 1e-9)
    assert r4.layout["data_tiles"] > 1


# ---- v1.8: better hardware never gives a worse frontier, with a list of known exceptions ----------------

GATE_TIMES = ("t_1q", "t_2q", "t_reposition", "t_measure", "t_reset", "t_cool")
TRANSPORT = ("t_hop", "t_split", "t_merge", "t_junction_in", "t_junction_out")
IMPROVEMENTS = {
    "p_2q halved": lambda v: v.update(p_2q=0.5 * v["p_2q"]),
    "gate times x0.7": lambda v: v.update({k: 0.7 * v[k] for k in GATE_TIMES}),
    "transport x0.7": lambda v: v.update({k: 0.7 * v[k] for k in TRANSPORT}),
    "T2 doubled": lambda v: v.update(T2=2 * v["T2"]),
    "zone doubled": lambda v: v.update(S=2 * v["S"]),
}
# (circuit, generation, improvement) -> why a worse frontier is a real effect, not a bug. Empty so far
# (2026-11-23); a new entry needs its reason checked by hand.
KNOWN_EXCEPTIONS: dict = {}
MONO_CIRCUITS = [("toffoli", {}), ("cuccaro_adder", {"n": 2}), ("qft", {"n": 3}), ("ghz", {"n": 5}),
                 ("parallel_t", {"n": 3, "layers": 2}), ("t_ladder", {"n_t": 12})]


@pytest.mark.parametrize("gen", [2, 3, 5])
@pytest.mark.parametrize("name,kw", MONO_CIRCUITS)
def test_better_hardware_never_gives_a_worse_frontier(name, kw, gen):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = replace(load_model(ROOT / "configs/model/roadmap.yaml"), scan_d=(3, 5), scan_F_T=(1, 2, 4), scan_F_Y=(1,),
                    scan_tiles=(1, 4), scan_factory_tiles=(1,))
        cfg = load_hardware(hardware_path(f"gen{gen}"))
        base = estimate(build(name, **kw), cfg, m)
        for what, change in IMPROVEMENTS.items():
            values = dict(cfg.values)
            change(values)
            better = estimate(build(name, **kw), replace(cfg, values=values), m)
            worse = [(p.physical_qubits, p.runtime) for p in base.frontier
                     if not any(q.physical_qubits <= p.physical_qubits and q.runtime <= p.runtime * (1 + 1e-9)
                                for q in better.frontier)]
            if (name, gen, what) in KNOWN_EXCEPTIONS:
                continue
            assert not worse, f"{what}: points no longer reached {worse}"
