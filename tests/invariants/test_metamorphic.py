"""L3, metamorphic relations: where the true answer is unknown, how answers must relate across runs.

    time scaling    every time (T2 and the decoder's times too) x c: runtime x c exactly, errors and sweeps equal
    relabelling     permuting qubit labels leaves runtime, qubits and sweeps unchanged in one zone; P_mem moves
                    by under 0.1% (labels set the order of visits within a sweep, and so each patch's idle
                    time). On the tiled chip placement breaks ties
                    by patch number, so results depend on labels: a known exception, marked xfail (found
                    2026-11-23: GHZ-6 at gen3 runs 35% longer after a shuffle)
    two copies      the circuit twice on separate qubits: qubits and P_mem never fall; one zone: runtime
                    never falls either (on the tiled chip F_T counts per tile, so more tiles bring more
                    factories and the copies can finish sooner: not a violation)
    concatenation   the circuit followed by itself: runtime and P_mem never fall
    inverse         the inverse circuit lowers to the same T and CNOT counts
"""

import random
import warnings
from dataclasses import replace

import pytest

from conftest import ROOT
from helpers import schedule_once
from ion_estimator.circuit import Circuit
from ion_estimator.config import hardware_path, load_hardware, load_model
from ion_estimator.hardware import HardwareModel
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.scheduler import schedule
from ion_estimator.tiled import schedule_tiled

CIRCUITS = [("toffoli", {}), ("cuccaro_adder", {"n": 3}), ("qft", {"n": 4}), ("ghz", {"n": 6}),
            ("parallel_t", {"n": 4, "layers": 3}), ("random_clifford_t", {"n": 5, "depth": 15}),
            ("qpe", {"n_counting": 3}), ("grover", {"n": 3})]
TIMES = ("t_1q", "t_2q", "t_reposition", "t_measure", "t_reset", "t_hop", "t_split", "t_merge", "t_junction_in",
         "t_junction_out", "t_cool", "T2", "t_comm", "t_compute", "alpha_dec")
INVERSE = {"t": "tdg", "tdg": "t", "s": "sdg", "sdg": "s"}
ANGLED = {"rz", "rx", "ry", "p", "cp", "crz"}
SCHEDULERS = {"one zone": (schedule, "default", None), "tiled": (schedule_tiled, "tiled", 4)}


def setup(kind, gen):
    fn, mname, G = SCHEDULERS[kind]
    model = load_model(ROOT / f"configs/model/{mname}.yaml")
    cfg = load_hardware(hardware_path(f"gen{gen}"), G=G) if G else load_hardware(hardware_path(f"gen{gen}"))
    return fn, model, HardwareModel.from_config(cfg)


def low(c, model):
    return lower(c, model.error_budget / 3, model.rotation_synthesis, model.measure_all_at_end)


def relabel(c, perm):
    out = Circuit(c.name + "_relabelled", c.n_qubits)
    for g in c.gates:
        out.add(g.name, *[perm[q] for q in g.qubits], params=g.params)
    return out


def copies(c):
    out = Circuit(c.name + "_x2", 2 * c.n_qubits)
    for shift in (0, c.n_qubits):
        for g in c.gates:
            out.add(g.name, *[q + shift for q in g.qubits], params=g.params)
    return out


def concat(c):
    out = Circuit(c.name + "_twice", c.n_qubits)
    for g in c.gates + c.gates:
        out.add(g.name, *g.qubits, params=g.params)
    return out


def inverse(c):
    out = Circuit(c.name + "_inverse", c.n_qubits)
    for g in reversed(c.gates):
        name = INVERSE.get(g.name, g.name)
        params = tuple(-x for x in g.params) if g.name in ANGLED else g.params
        out.add(name, *g.qubits, params=params)
    return out


def run(fn, c, hw, model, d=3, F_T=2, F_Y=1):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return schedule_once(fn, low(c, model), hw, model, d, F_T, F_Y)


@pytest.mark.parametrize("gen", [3, 5])
@pytest.mark.parametrize("kind", list(SCHEDULERS))
@pytest.mark.parametrize("c", [2.0, 0.37])
def test_scaling_every_time_scales_the_runtime_only(kind, gen, c):
    fn, model, hw = setup(kind, gen)
    scaled = replace(hw, **{k: getattr(hw, k) * c for k in TIMES})
    for name, kw in CIRCUITS:
        a, b = run(fn, build(name, **kw), hw, model), run(fn, build(name, **kw), scaled, model)
        assert a.feasible == b.feasible
        if a.feasible:
            assert b.runtime == pytest.approx(c * a.runtime, rel=1e-9), name
            assert (b.n_sweeps, b.P_mem, b.P_T, b.P_Y) == pytest.approx((a.n_sweeps, a.P_mem, a.P_T, a.P_Y), rel=1e-9), name


@pytest.mark.parametrize("gen", [3, 5])
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_relabelling_qubits_changes_nothing_in_one_zone(gen, seed):
    fn, model, hw = setup("one zone", gen)
    for name, kw in CIRCUITS:
        c = build(name, **kw)
        perm = list(range(c.n_qubits))
        random.Random(seed).shuffle(perm)
        a, b = run(fn, c, hw, model), run(fn, relabel(c, perm), hw, model)
        assert (b.runtime, b.peak_ions, b.n_sweeps) == pytest.approx((a.runtime, a.peak_ions, a.n_sweeps), rel=1e-9), name
        # labels set the order of visits within a sweep, so each patch's idle time moves a little
        assert b.P_mem == pytest.approx(a.P_mem, rel=1e-3), name


@pytest.mark.xfail(reason="tiled placement breaks ties by patch number, so labels matter (found 2026-11-23)",
                   strict=False)
def test_relabelling_qubits_changes_nothing_on_the_tiled_chip():
    fn, model, hw = setup("tiled", 3)
    c = build("ghz", n=6)
    perm = list(range(c.n_qubits))
    random.Random(1).shuffle(perm)
    a, b = run(fn, c, hw, model), run(fn, relabel(c, perm), hw, model)
    assert b.runtime == pytest.approx(a.runtime, rel=1e-9)


@pytest.mark.parametrize("gen", [3, 5])
@pytest.mark.parametrize("kind", list(SCHEDULERS))
def test_two_copies_never_need_fewer_qubits_or_less_memory_error(kind, gen):
    fn, model, hw = setup(kind, gen)
    for name, kw in CIRCUITS:
        c = build(name, **kw)
        a, b = run(fn, c, hw, model), run(fn, copies(c), hw, model)
        if a.feasible and b.feasible:
            assert b.peak_ions >= a.peak_ions and b.P_mem >= a.P_mem * (1 - 1e-12), name
            if kind == "one zone":
                assert b.runtime >= a.runtime * (1 - 1e-12), name


@pytest.mark.parametrize("gen", [3, 5])
@pytest.mark.parametrize("kind", list(SCHEDULERS))
def test_a_circuit_followed_by_itself_never_runs_faster(kind, gen):
    fn, model, hw = setup(kind, gen)
    for name, kw in CIRCUITS:
        c = build(name, **kw)
        a, b = run(fn, c, hw, model), run(fn, concat(c), hw, model)
        if a.feasible and b.feasible:
            assert b.runtime >= a.runtime * (1 - 1e-12) and b.P_mem >= a.P_mem * (1 - 1e-12), name


@pytest.mark.parametrize("name,kw", CIRCUITS)
def test_the_inverse_circuit_lowers_to_the_same_t_and_cnot_counts(name, kw):
    model = load_model(ROOT / "configs/model/default.yaml")
    c = build(name, **kw)
    if any(g.name in ("measure", "measure_x", "reset") for g in c.gates):
        pytest.skip("not unitary")
    a, b = low(c, model).counts, low(inverse(c), model).counts
    assert (a["T"], a["CNOT"]) == (b["T"], b["CNOT"])
