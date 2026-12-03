"""L1: solver.py pieces: Pareto front, tie rule, budget shares; the qubit profile."""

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
import csv
import gzip
import json
import sys
import warnings
import yaml
from conftest import ROOT
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.factories import FactoryChoice, YStateSupply
from ion_estimator.hardware import HardwareModel
from ion_estimator.report import POINT_COLUMNS, write_job
from ion_estimator.scheduler import QubitProfile
from ion_estimator.solver import DEFAULT_TILES, PointResult, estimate, pareto, tile_counts
from ion_estimator.tiled import schedule_tiled
from conftest import HW_PATH
from ion_estimator.config import ConfigError, load_hardware, load_model
from ion_estimator.solver import budget_shares, estimate, evaluate_point, synthesis_totals
from helpers import same

def pt(q, rt, chip):
    return PointResult(3, 1, 1, accepted=True, physical_qubits=q, runtime=rt, chip_places=chip)

THIRDS = (1 / 3, 1 / 3, 1 / 3)


def test_pareto_keeps_only_undominated(hw, model):
    from ion_estimator.solver import PointResult
    pts = [PointResult(3, 1, 1, True, physical_qubits=200, runtime=10.0),
           PointResult(3, 2, 1, True, physical_qubits=240, runtime=7.0),
           PointResult(3, 4, 2, True, physical_qubits=330, runtime=8.0),
           PointResult(5, 2, 1, True, physical_qubits=600, runtime=9.0)]
    front = pareto(pts)
    assert [(p.physical_qubits, p.runtime) for p in front] == [(200, 10.0), (240, 7.0)]


@pytest.mark.decision("52-63")
def test_smaller_chip_wins_a_tie():
    big, small, slow = pt(100, 1.00, 4000), pt(100, 1.04, 1000), pt(100, 1.20, 500)
    assert pareto([big, small, slow]) == [small]          # within 5%: the smaller chip; 20% slower is not a tie
    faster = pt(150, 0.5, 9000)
    assert pareto([big, small, faster]) == [small, faster]
    # a tie-break pick that a smaller point already beats gives way to the fastest of its size
    cheap = pt(90, 1.02, 100)
    assert pareto([cheap, big, small]) == [cheap, big]


@pytest.mark.decision(37, 48)
def test_comparison_split_for_other_estimators():
    """Kept only for exports to other estimators, which need one T count and their own shares."""
    s = budget_shares(0.01, THIRDS, uses_synthesis=False, uses_helpers=True)
    assert s == pytest.approx({"synthesis": 0.0, "helper": 0.005, "memory": 0.005})
    s = budget_shares(1.0, (0.5, 0.3, 0.2), uses_synthesis=False, uses_helpers=True)
    assert s == pytest.approx({"synthesis": 0.0, "helper": 0.6, "memory": 0.4})


@pytest.mark.decision("52-63")
def test_profile_samples_keep_the_peak():
    prof = QubitProfile()
    for i in range(5000):
        prof.add(1.0, 10 + (i % 7), 500 if i == 3333 else 2, 1, 0)
    s = prof.samples(100)
    assert len(s) <= 100 and max(sum(x[1:]) for x in s) == 10 + 3333 % 7 + 1 + 500
    assert prof.average() == pytest.approx(prof.ion_seconds / 5000)
    same = QubitProfile()
    for _ in range(10):
        same.add(0.5, 3, 0, 0, 0)
    assert same.segs == [(0.0, 3, 0, 0, 0)] and same.average() == 3
