"""L1 (sims): the noise model, its scaling and the idle law."""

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
import re
from dataclasses import replace
from sims.experiments import interval as iv


def test_generation_0_rates_by_hand():
    n = noise.generation(0)
    assert (n.p_2q, n.p_1q) == (7.9e-4, 2.5e-5)
    assert n.p_meas == n.p_reset == n.p_2q                       # decision 68b: equal to p_2q
    assert n.idle(0.055) == pytest.approx(5e-4)                  # Helios: 5e-4 per 55 ms, T2 = 110 s
    assert n.t_layer == pytest.approx(70e-6 + 614e-6)
    assert n.t_visit_fixed == pytest.approx(2050e-6 + 2 * 5e-6 + 120e-6 + 10e-6)


def test_scale_multiplies_every_error_and_no_time():
    a, b = noise.generation(3), noise.generation(3, scale=20)
    for k in ("p_1q", "p_2q", "p_meas", "p_reset", "idle_rate"):
        assert getattr(b, k) == pytest.approx(20 * getattr(a, k))
    for k in ("t_1q", "t_layer", "t_cool", "t_measure", "t_reset"):
        assert getattr(b, k) == getattr(a, k)
    with pytest.raises(ValueError):
        noise.generation(0, scale=1000)


def test_single_qubit_error_stays_below_two_qubit_error():       # decision 67
    for g in range(7):
        n = noise.generation(g)
        assert n.p_1q / n.p_2q == pytest.approx(2.5e-5 / 7.9e-4, rel=2e-3)


def test_quadratic_term_off_by_default_leaves_the_idle_error_unchanged():
    nz = noise.generation(3, scale=10)
    for t in (0.0, 1e-3, 0.1, 5.0):
        assert nz.idle(t) == min(0.5, nz.idle_rate * t)


def test_idle_law_composes_linear_and_quadratic_as_independent_flips():
    nz = replace(noise.generation(3), idle_rate=0.02, quad_freq=0.3)
    t = 0.4
    a, b = 0.02 * t, math.sin(math.pi * 0.3 * t) ** 2
    assert nz.idle(t) == pytest.approx(a + b - 2 * a * b)
    assert float(iv.chunk(t, 0.02, 0.3)) == pytest.approx(nz.idle(t))


def test_scaling_multiplies_both_idle_terms_by_s_while_the_angle_is_small():
    gamma, f, t = 4.5e-3, 0.1, 5e-3
    n1, s1 = iv.scaled_noise(3, noise.hardware(3).p_2q, gamma, f)
    n2, s2 = iv.scaled_noise(3, 2e-3, gamma, f)
    assert s1 == pytest.approx(1.0)
    assert n2.idle(t) / n1.idle(t) == pytest.approx(s2, rel=1e-3)
    assert n2.p_2q / n1.p_2q == pytest.approx(s2)
