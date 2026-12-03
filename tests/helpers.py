"""Helpers shared by the test levels (v1.8, docs/testing.md). Fixtures live in conftest.py."""

import random
from dataclasses import fields

import pytest

from ion_estimator.config import hardware_path
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import YStateSupply, make_factory
from ion_estimator.library import build
from ion_estimator.lowering import lower

HW = {name: hardware_path(name)
      for name in ("example_placeholder", "qccd_2029_apollo_roadmap", "qccd_very_optimistic")}
CIRCUITS = [("t_ladder", {"n_t": 20}), ("toffoli", {}), ("cuccaro_adder", {"n": 3}),
            ("random_clifford_t", {"n": 6, "depth": 20}), ("parallel_t", {"n": 6, "layers": 4}),
            ("qft", {"n": 4})]
SKIP_FIELDS = {"sweeps", "visits"}


def outcome(r):
    """A schedule result as a dict, without the per-sweep records."""
    return {f.name: getattr(r, f.name) for f in fields(r) if f.name not in SKIP_FIELDS}


def same(a, b, rel=1e-9):
    """Equal, floats to rounding (also inside dicts)."""
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k], rel) for k in a)
    if isinstance(a, float) or isinstance(b, float):
        return a == pytest.approx(b, rel=rel, abs=1e-18)
    return a == b


def run_three(fn, lc, hw, model, d, F_T, F_Y, seed, **kw):
    """One schedule built three ways: every sweep built, idle sweeps fast-forwarded, traced."""
    factory, ysup, dec = make_factory(model.factory, hw), YStateSupply(hw), DecoderModel.from_hardware(hw)
    res = [fn(lc, hw, model, d, F_T, F_Y, factory, ysup, dec, rng=random.Random(seed), **extra, **kw)
           for extra in ({"skip_idle": False}, {"skip_idle": True}, {"record_trace": True})]
    return [outcome(r) for r in res]


def lowered(name, kw, model):
    return lower(build(name, **kw), model.error_budget / 3, model.rotation_synthesis,
                 model.measure_all_at_end)


def schedule_once(fn, lc, hw, model, d=3, F_T=1, F_Y=1, seed=0, **kw):
    """One schedule with the default supplies and decoder."""
    factory, ysup, dec = make_factory(model.factory, hw), YStateSupply(hw), DecoderModel.from_hardware(hw)
    return fn(lc, hw, model, d, F_T, F_Y, factory, ysup, dec, rng=random.Random(seed), **kw)
