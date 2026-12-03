"""L3, options that must change nothing, over a grid of circuits and generations:

    skip_dominated      skipping points by their floors (decision 60) keeps the frontier
    early stop          stopping a point once over budget (decision 66) keeps every accepted point
    tracing             a traced estimate has the same frontier as an untraced one
    loss section        a hardware file with a `loss` section of zeros is the file without one (decision 72)
    seeds               the same seed gives the same estimate, drawn factories and S corrections included
"""

import warnings
from dataclasses import replace

import pytest

from conftest import ROOT
from ion_estimator import solver
from ion_estimator.config import hardware_path, load_hardware, load_model
from ion_estimator.library import build
from ion_estimator.solver import estimate

CIRCUITS = [("toffoli", {}), ("cuccaro_adder", {"n": 2}), ("qft", {"n": 3}), ("ghz", {"n": 5}),
            ("parallel_t", {"n": 3, "layers": 2}), ("t_ladder", {"n_t": 12})]
GENS = [2, 3, 5]


def small_roadmap(**kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = load_model(ROOT / "configs/model/roadmap.yaml")
    return replace(m, scan_d=(3, 5), scan_F_T=(1, 2, 4), scan_F_Y=(1,), scan_tiles=(1, 4), scan_factory_tiles=(1,), **kw)


def est(c, gen, model, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return estimate(c, load_hardware(hardware_path(f"gen{gen}")), model, **kw)


def front(r):
    return [(p.physical_qubits, round(p.runtime, 12), p.d, p.F_T, p.F_Y, p.placement, p.factory_design,
             p.layout.get("G")) for p in r.frontier]


def accepted(r):
    return sorted((p.d, p.F_T, p.F_Y, p.placement, p.factory_tiles, p.factory_design, p.layout.get("G"),
                   p.physical_qubits, round(p.runtime, 12)) for p in r.points if p.accepted)


@pytest.mark.decision(60)
@pytest.mark.parametrize("gen", GENS)
@pytest.mark.parametrize("name,kw", CIRCUITS)
def test_skipping_dominated_points_keeps_the_frontier(name, kw, gen):
    c = build(name, **kw)
    a, b = est(c, gen, small_roadmap()), est(c, gen, small_roadmap(skip_dominated=False))
    assert front(a) == front(b)
    assert not any("INTERNAL" in r for p in b.points for r in p.reasons)


@pytest.mark.decision(66)
@pytest.mark.parametrize("gen", GENS)
@pytest.mark.parametrize("name,kw", CIRCUITS)
def test_the_early_stop_never_rejects_an_accepted_point(monkeypatch, name, kw, gen):
    c = build(name, **kw)
    m = small_roadmap(skip_dominated=False)
    a = est(c, gen, m)
    for fn_name in ("schedule", "schedule_tiled"):
        fn = getattr(solver, fn_name)
        monkeypatch.setattr(solver, fn_name, lambda *x, _fn=fn, **k: _fn(*x, **{**k, "error_limit": None}))
    b = est(c, gen, m)
    assert accepted(a) == accepted(b) and front(a) == front(b)


@pytest.mark.parametrize("name,kw", CIRCUITS[:3])
def test_tracing_keeps_the_frontier(name, kw):
    c = build(name, **kw)
    m = small_roadmap(skip_dominated=False)
    assert front(est(c, 3, m)) == front(est(c, 3, m, record_trace=True))


@pytest.mark.decision(72)
def test_a_loss_section_of_zeros_is_no_loss_section(tmp_path):
    text = hardware_path("gen3").read_text() + (
        "\nloss:\n  p_erase: {value: 0.0}\n  loss_rate: {value: 0.0, unit: \"1/s\"}\n"
        "  t_reload: {value: 0.0, unit: ms}\n  t_leak_detect: {value: 0.0, unit: us}\n")
    p = tmp_path / "gen3.yaml"
    p.write_text(text)
    m = small_roadmap()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = estimate(build("toffoli"), load_hardware(hardware_path("gen3")), m)
        b = estimate(build("toffoli"), load_hardware(p), m)
    assert front(a) == front(b) and all(not q.loss for q in b.points)


@pytest.mark.parametrize("model_name", ["random", "tiled"])
def test_the_same_seed_gives_the_same_estimate(model_name):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = replace(load_model(ROOT / f"configs/model/{model_name}.yaml"), scan_d=(3,), scan_F_T=(1, 2), scan_F_Y=(1,),
                    n_seeds=3 if model_name == "random" else 1)
    c = build("toffoli")
    a, b = est(c, 3, m), est(c, 3, m)
    assert front(a) == front(b) and accepted(a) == accepted(b)
    assert [p.runtime_spread for p in a.points] == [p.runtime_spread for p in b.points]
