"""L1, hostile inputs: degenerate or malformed circuits and configs are handled, or refused with a clear message.

Behaviour fixed on 2026-11-23 from a probe of the estimator: an empty circuit (or a lone rotation by 0) is one
point with no qubits and no time; a circuit whose qubits are unused costs only what it uses; a two-qubit error
above threshold leaves no frontier; malformed gates, qubits and units are refused."""

import math
import warnings
from dataclasses import replace

import pytest

from conftest import ROOT
from ion_estimator.circuit import Circuit, load_circuit
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.solver import estimate


@pytest.fixture(scope="module")
def small():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = load_model(ROOT / "configs/model/roadmap.yaml")
    return replace(m, scan_d=(3, 5), scan_F_T=(1, 2), scan_F_Y=(1,), scan_tiles=(1, 4), scan_factory_tiles=(1,))


def est(c, model, cfg=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return estimate(c, cfg or load_hardware(hardware_path("gen3")), model)


@pytest.mark.parametrize("c", [Circuit("empty", 1), Circuit("no_qubits", 0),
                               Circuit("rz0", 1).add("rz", 0, params=(0.0,))])
def test_nothing_to_do_is_one_free_point(small, c):
    r = est(c, small)
    assert len(r.frontier) == 1 and r.frontier[0].physical_qubits == 0 and r.frontier[0].runtime == 0.0


def test_unused_qubits_cost_nothing(small):
    a = est(Circuit("one", 1).add("t", 0), small)
    b = est(Circuit("six", 6).add("t", 0), small)
    assert [(p.physical_qubits, p.runtime) for p in a.frontier] == [(p.physical_qubits, p.runtime) for p in b.frontier]


def test_a_cnot_star_and_reuse_after_measurement_schedule(small):
    star = Circuit("star", 8)
    for t in range(1, 8):
        star.add("cx", 0, t)
    reuse = Circuit("reuse", 1).add("h", 0).add("measure", 0).add("reset", 0).add("t", 0)
    for c in (star, reuse):
        r = est(c, small)
        assert r.frontier and all(p.runtime > 0 for p in r.frontier)


def test_a_clifford_rotation_needs_no_t_gates(small):
    lc = lower(Circuit("rz", 1).add("rz", 0, params=(math.pi / 2,)), 1e-3, small.rotation_synthesis, True)
    assert lc.counts["T"] == 0 and lc.n_rotations == 0


def test_two_qubit_error_above_threshold_leaves_no_frontier(small):
    cfg = load_hardware(hardware_path("gen3"))
    r = est(build("toffoli"), small, replace(cfg, values=dict(cfg.values, p_2q=2 * cfg.values["p_th"])))
    assert r.frontier == []


def test_a_long_t_chain_over_budget_has_no_frontier_but_reasons(small):
    r = est(build("t_ladder", n_t=300), replace(small, scan_d=(3,)))
    assert r.frontier == [] and all(p.reasons for p in r.points if not p.accepted)


@pytest.mark.parametrize("make,match", [
    (lambda: Circuit("x", 1).add("foo", 0), "unsupported gate"),
    (lambda: Circuit("x", 1).add("h", 3), "out of range"),
    (lambda: Circuit("x", 2).add("cx", 1, 1), "repeats a qubit"),
    (lambda: Circuit("x", 2).add("cx", 0), "acts on 2"),
    (lambda: Circuit("x", 1).add("rz", 0), "parameter"),
])
def test_malformed_gates_are_refused(make, match):
    with pytest.raises(ValueError, match=match):
        make()


def test_broken_qasm_is_refused(tmp_path):
    p = tmp_path / "bad.qasm"
    p.write_text("OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[2];\nfoo q[0];\n")
    with pytest.raises(Exception):
        load_circuit(str(p))


@pytest.mark.parametrize("edit,match", [
    (("gates", "t_2q", "{value: 50, unit: parsec}"), "unit"),
    (("memory", "T2", "{value: null}"), "no value"),
])
def test_bad_hardware_values_are_refused(tmp_path, edit, match):
    import yaml
    section, key, raw = edit
    data = yaml.safe_load(hardware_path("gen3").read_text())
    data[section][key] = yaml.safe_load(raw)
    p = tmp_path / "bad.yaml"
    p.write_text(yaml.safe_dump(data))
    with pytest.raises((ConfigError, ValueError), match=match):
        load_hardware(p)


def test_a_zone_one_ion_short_of_two_patches_is_rejected_unscheduled(small):
    cfg = load_hardware(hardware_path("gen3"))
    two = 2 * (2 * 3 * 3 - 1)
    m = replace(small, scan_d=(3,), scan_tiles=(1,))
    ok = est(build("toffoli"), m, replace(cfg, values=dict(cfg.values, S=float(two))))
    short = est(build("toffoli"), m, replace(cfg, values=dict(cfg.values, S=float(two - 1))))
    assert ok.frontier and short.frontier == [] and short.n_zone_too_small > 0


def test_a_scan_with_one_value_each_works(small):
    m = replace(small, scan_d=(3,), scan_F_T=(1,), scan_tiles=(1,), scan_placement=("per_tile",))
    assert est(build("toffoli"), m).frontier
