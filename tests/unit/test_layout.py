"""L1: layout.py, the tiled chip's geometry and route times."""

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

APOLLO = ROOT / "configs/hardware/old_configs/qccd_2029_apollo_roadmap.yaml"

def hw_of(G=1, c="patch", **kw):
    hw = HardwareModel.from_config(load_hardware(APOLLO, G=G, crystal_ions=c))
    return replace(hw, **kw) if kw else hw


@pytest.mark.decision("27-33")
def test_tile_grid_and_rings():
    assert tile_grid(1) == (1, 1) and tile_grid(4) == (2, 2) and tile_grid(16) == (4, 4)
    assert tile_grid(5) == (3, 2)
    assert ring_slots(2, 1) == 12 and ring_slots(2, 2) == 20
    assert rings_for(2, 12) == 1 and rings_for(2, 13) == 2


@pytest.mark.decision("27-33")
def test_slot_distances_match_the_figure():
    chip = build_chip(1, 2, 12)                     # the agreed figure: 2 × 2 zone, one ring
    ms = Counter(s.m for s in chip.slots[0])
    assert ms == {1: 8, 2: 4}                       # 8 side slots beside the zone, 4 corners
    assert chip.entries == 8


@pytest.mark.decision("27-33")
def test_route_time_counts_hops_junctions_and_crystals():
    hw = hw_of()
    one = route_time(hw, 5, 1)
    assert one == pytest.approx(hw.t_split + 5 * hw.t_hop + 2 * t_cross(hw) + hw.t_merge)
    assert route_time(hw, 5, 2) - one == pytest.approx(5 * hw.t_hop + t_cross(hw))   # ring r: r·d hops, r+1 junctions
    hw4 = hw_of(c=4)                                 # 49 ions at d = 5 -> 13 crystals
    assert route_time(hw4, 5, 1) - one == pytest.approx(12 * t_interval(hw4))
    assert queue_time(hw4, 5, 2) == pytest.approx(hw4.t_split + hw4.t_merge + 2 * 13 * t_interval(hw4))


@pytest.mark.decision("27-33")
def test_borders_and_central_factory_tiles():
    chip = build_chip(4, 2, 12, factory_tiles=1)
    assert len(chip.borders(0, 3)) == 2 and chip.borders(0, 1) == [(0, 1)]
    chip9 = build_chip(9, 2, 12, factory_tiles=1)
    assert chip9.factory_tiles == (4,)              # the centre of a 3 × 3 arrangement
