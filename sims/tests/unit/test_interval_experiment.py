"""L1 (sims): experiment 11's grid, plan, curve analysis and output files."""

import math
import re
from dataclasses import replace
import numpy as np
import pytest
from sims import noise
from sims.experiments import interval as iv
from sims.memory import memory_circuit

def _rows(d, gamma, f, taus, px, shots=10**6, rounds=9, basis="X"):
    out = []
    for t, y in zip(taus, px):
        P = 0.5 * (1 - (1 - 2 * y) ** rounds)                   # failure per shot of rounds at y per round
        out.append({"d": d, "basis": basis, "gamma": gamma, "f": f, "tau": t, "rounds": rounds,
                    "shots": shots, "errors": int(round(P * shots))})
    return out


def test_q_period_is_what_the_circuit_applies_to_a_data_qubit():
    gamma, f, tau = 4.5e-3, 0.1, 0.02
    nz, s = iv.scaled_noise(3, 2e-3, gamma, f)
    text = str(memory_circuit(3, 2, "X", nz, t_wait=tau))
    zs = [float(x) for x in re.findall(r"Z_ERROR\(([0-9.e-]+)\)", text)]
    wait = nz.idle(tau + nz.t_visit_fixed)
    layer = nz.idle(nz.t_layer)
    assert any(z == pytest.approx(wait, rel=1e-4) for z in zs)          # Stim prints 6 digits
    assert any(z == pytest.approx(layer, rel=1e-4) for z in zs)
    keep = (1 - 2 * wait) * (1 - 2 * layer) ** 4
    q = iv.q_period(tau, s * gamma, math.sqrt(s) * f, nz.t_visit_fixed, nz.t_layer)
    assert float(q) == pytest.approx((1 - keep) / 2)


def test_tau_grid_starts_back_to_back_and_stays_where_the_quadratic_term_is_valid():
    p2 = noise.hardware(3).p_2q
    g = iv.tau_grid(0.0, 1.0, p2, f_sim=4.5, t_fixed=7e-4)
    assert g[0] == 0.0 and all(b > a for a, b in zip(g, g[1:]))
    assert all(4.5 * (t + 7e-4) < 0.5 for t in g)
    est = iv.tau_estimate(4.5e-3, 0.0, p2)
    assert est == pytest.approx(p2 / 4.5e-3)
    lin = iv.tau_grid(4.5e-3, 0.0, p2, f_sim=0.0, t_fixed=7e-4)
    assert len(lin) == iv.N_TAU + 1 and lin[1] == pytest.approx(est / iv.TAU_SPAN, rel=1e-5)


def test_plan_has_one_z_point_per_distance_and_no_curve_without_idle():
    pts = iv.plan(3, 2e-3, (3, 5), (0.0, 1.0), (0.0, 0.1))
    z = [p for p in pts if p[1] == "Z"]
    assert sorted(p[0] for p in z) == [3, 5]
    assert not any(p[1] == "X" and p[2] == 0 and p[3] == 0 for p in pts)
    assert {(p[2], p[3]) for p in pts if p[1] == "X"} == set(iv.curves(3, (0.0, 1.0), (0.0, 0.1)))


def test_curve_result_stops_before_saturation_and_flags_feasibility():
    nz, s = iv.scaled_noise(3, 2e-3, 0.0, 0.0)
    tv = iv.t_visit(nz)
    taus = [0.0] + list(np.geomspace(1e-3, 1.0, 10))
    law = {"B": 5e-4, "eps": 1.0, "alpha": 1.5}
    px = [float(iv.law_px(t, s * 0.02, 0.0, nz, **law)) for t in taus]
    px[-1] = 0.04                                          # a saturated end, where R would fall again
    rows = _rows(3, 0.02, 0.0, taus, px)
    c = iv.curve_result(rows, 3, 0.02, 0.0, (5e-4, 1e-6), tv)
    assert c["interior"] and c["feasible"] and c["gain"] > iv.GAIN_MIN
    assert all(q["p_X"] <= iv.SAT_RATIO * px[0] for q in c["points"])


def test_output_never_goes_over_an_existing_file(tmp_path):
    p = iv.output_path("gen3", tmp_path)
    assert p.parent == tmp_path and not p.exists() and p.name.startswith("interval_gen3_")
