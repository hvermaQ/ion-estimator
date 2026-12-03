"""L1: placement.py, greedy placement and the traveller rule."""

from collections import Counter
from dataclasses import replace
import pytest
from conftest import ROOT
from ion_estimator.config import load_hardware, load_model
from ion_estimator.hardware import HardwareModel
from ion_estimator.layout import (build_chip, queue_time, ring_slots, rings_for, route_time,
                                             t_cross, t_interval, tile_grid)
from ion_estimator.library import build
from ion_estimator.lowering import LogicalOp
from ion_estimator.placement import (cnot_pairs, cross_tile_cnots, greedy_placement, may_stay,
                                                traveller)
from ion_estimator.solver import estimate, evaluate_point

def _chain(n):
    return [LogicalOp(i, "CNOT", (i, i + 1), (), "") for i in range(n - 1)]


@pytest.mark.decision("27-33")
def test_greedy_keeps_a_chain_together():
    pairs = cnot_pairs(_chain(8))
    where = greedy_placement(list(range(8)), [0, 1], pairs)
    assert Counter(where.values()) == {0: 4, 1: 4}  # balanced
    assert cross_tile_cnots(pairs, where) == 1      # like D1-D4 | D5-D8, not alternating (7)


@pytest.mark.decision("27-33")
def test_one_visit_capacity_avoids_needless_spreading():
    pairs = cnot_pairs(_chain(3))
    assert len(set(greedy_placement([0, 1, 2], [0, 1, 2, 3], pairs).values())) == 3
    assert len(set(greedy_placement([0, 1, 2], [0, 1, 2, 3], pairs, one_visit=5).values())) == 1


@pytest.mark.decision("27-33")
def test_traveller_and_balance_limit():
    op = LogicalOp(0, "CNOT", (0, 1), (), "")
    tile_of = {0: 0, 1: 1}
    load = Counter({0: 3, 1: 3})
    assert traveller(op, {0: 1, 1: None}, tile_of, load) == 0     # 0's next partner is in tile 1
    assert traveller(op, {0: None, 1: 0}, tile_of, load) == 1
    assert traveller(op, {0: None, 1: None}, tile_of, Counter({0: 2, 1: 5})) == 1   # from the busier tile
    assert may_stay(1, Counter({0: 3, 1: 3}))
    assert not may_stay(1, Counter({0: 1, 1: 4}))
