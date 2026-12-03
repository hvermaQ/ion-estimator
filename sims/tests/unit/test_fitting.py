"""L1 (sims): per-round conversion, power-law and threshold fits, optimum and law fits."""

import math
import warnings
import numpy as np
import pymatching
import pytest
import stim
from ion_estimator import qec
from sims import noise
from sims.fit import fit_power_law, per_round, rate
from sims.memory import memory_circuit
from sims.sample import collect, task
from sims.surface import Patch
from sims.cnot import cnot_circuit
from sims.decoders import OrderedMatching, _faults
from sims.fit import fit_threshold
from sims.experiments.idle import weight
from sims.timing import decode_seconds, fit_scaling
import re
from dataclasses import replace
from sims.experiments import interval as iv
from sims.experiments.tgadget import k_needed
from sims.gadgets import LINKS, chain_circuit, t_gadget_circuit
from sims.multi import Sim


def test_per_round_undoes_the_accumulation():
    q, r = 1e-3, 21
    P = 0.5 * (1 - (1 - 2 * q) ** r)                      # r rounds, an odd number of flips fails
    assert per_round(P, r) == pytest.approx(q)
    p, s = rate(500, 1_000_000, 10)
    assert p == pytest.approx(5e-5, rel=1e-2) and s == pytest.approx(p / math.sqrt(500), rel=2e-2)


def test_fit_recovers_known_values():
    rng = np.random.default_rng(0)
    A, p_th = 0.05, 0.008
    pts = []
    for p in (1e-3, 2e-3, 4e-3):
        for d in (3, 5, 7):
            y = A * (p / p_th) ** ((d + 1) / 2)
            pts.append((p, d, y * math.exp(rng.normal(0, 0.03)), 0.03 * y))
    f = fit_power_law(pts)
    assert f.A == pytest.approx(A, abs=3 * f.A_err) and f.p_th == pytest.approx(p_th, abs=3 * f.p_th_err)
    assert f.A_err / f.A < 0.1 and f.p_th_err / f.p_th < 0.05
    assert f.p_logical(2e-3, 5) == pytest.approx(A * (2e-3 / p_th) ** 3, rel=0.1)
    with pytest.raises(ValueError):
        fit_power_law([(1e-3, 3, 1e-4, 1e-5), (2e-3, 3, 4e-4, 1e-5)][:1])


def test_threshold_fit_with_fixed_A():
    A, p_th = 0.04, 0.007
    pts = [(p, d, A * (p / p_th) ** ((d + 1) / 2), 0.02 * A * (p / p_th) ** ((d + 1) / 2))
           for p in (1e-3, 2e-3) for d in (3, 5)]
    got, err = fit_threshold(pts, A)
    assert got == pytest.approx(p_th, rel=1e-6) and 0 < err < 0.05 * p_th


def test_scaling_fit_recovers_a_power_law():
    alpha, beta = fit_scaling([(n, 3e-9 * n ** 1.3) for n in (9, 25, 49, 81)])
    assert alpha == pytest.approx(3e-9, rel=1e-6) and beta == pytest.approx(1.3)
    with pytest.raises(ValueError):
        fit_scaling([(9, 1e-6)])


def test_optimum_finds_the_vertex_not_the_lowest_sample():
    period = np.geomspace(1e-3, 1.0, 15)
    true = 0.03
    R = 1e-2 * np.exp(0.8 * np.log(period / true) ** 2)
    opt = iv.optimum(period, R, 0.01 * R)
    assert opt["interior"] and opt["period"] == pytest.approx(true, rel=0.05)
    assert opt["lo"] <= opt["period"] <= opt["hi"]


def test_fit_law_recovers_its_parameters_and_the_law_optimum_is_its_minimum():
    nz, s = iv.scaled_noise(3, 2e-3, 0.0, 0.0)
    law = {"B": 4e-4, "eps": 1.2, "alpha": 1.45}
    cs = []
    for gamma, f in ((0.02, 0.0), (0.0, 0.3), (0.005, 0.1)):
        taus = [0.0] + list(np.geomspace(2e-4, 0.1, 10))
        taus = [t for t in taus if iv.valid(t, math.sqrt(s) * f, nz.t_visit_fixed)]
        pts = [{"tau": t, "p_X": float(iv.law_px(t, s * gamma, math.sqrt(s) * f, nz, **law)),
                "err": 0.01 * float(iv.law_px(t, s * gamma, math.sqrt(s) * f, nz, **law))} for t in taus]
        cs.append({"gamma": gamma, "f": f, "points": pts})
    fit = iv.fit_law(cs, 3, nz, s)
    assert fit["alpha"] == pytest.approx(1.45, rel=1e-3) and fit["eps"] == pytest.approx(1.2, rel=1e-3)
    assert fit["implied_g"] == pytest.approx(2 * 1.45 / 4, rel=1e-3)
    tau, gain, interior = iv.law_optimum(0.02, 0.0, nz, s, fit, pz=4e-4)
    grid = np.geomspace(1e-5, 0.5, 20000)            # before the idle error saturates
    R = iv.law_rate(grid, 0.02, 0.0, nz, s, fit, 4e-4)
    assert interior and gain > 1 and tau == pytest.approx(grid[np.argmin(R)], rel=0.01)


def test_law_reports_no_interior_minimum_when_waiting_always_pays():
    nz, s = iv.scaled_noise(3, 2e-3, 0.0, 0.0)
    _, _, interior = iv.law_optimum(1e-9, 0.0, nz, s, {"B": 4e-4, "eps": 1.0, "alpha": 1.5}, pz=4e-4)
    assert not interior


def test_k_needed_reads_where_the_curve_flattens():
    curve = {0: 9e-3, 1: 6e-3, 2: 3.2e-3, 3: 3.0e-3, 5: 2.9e-3, 8: 2.9e-3}
    pts = [{"p": 1e-3, "d": 5, "k": k, "error": e, "err": 1e-5} for k, e in curve.items()]
    assert k_needed(pts, 0.15) == 2
    assert k_needed(pts, 0.01) == 5
    assert k_needed([dict(q, d=3, error=3e-3) for q in pts] + pts, 0.15) == 2     # the worst (p, d) decides
