"""The tiled chip (v1.2; design decisions 27, 31, 32; docs/architecture.md).

The chip is a square grid of corridors. It is tiled into ``G`` identical tiles in a near-square
arrangement; each tile is one gate zone (a ``z × z`` block of patch slots, enough for the patches one
visit holds) with ``R`` rings of shelf slots around it, one patch per slot. Everything is measured in
slots: a slot is about ``d`` segments wide, corridors run between slots, and junctions sit where
corridors cross and where a storage or zone row joins a corridor.

Route from a slot to a zone, with ``m`` the Manhattan distance in slots from the slot to the zone block
(``m = 1`` for a slot beside the zone):

    hops      = m · d
    junctions = m + 1                    (leave the storage row, cross m − 1 corridors, enter the zone)
    one way   = t_split + hops·t_hop + junctions·t_cross + t_merge + (k − 1)·t_interval

with ``t_cross = t_junction_in + t_junction_out``, ``k`` the crystals the patch moves as
(``HardwareModel.crystals``), and ``t_interval = max(t_cross, t_split, t_merge)``: crystals follow
each other through the route, so after the first one the slowest stage sets the pace.

Traffic (decision 32): every move phase is limited by its busiest junctions as well as its longest
route. Two groups of junctions are counted: a zone's entries (``4z``: two rows per slot row, entered
from both sides), over which a phase's patches are spread evenly, and the corridor crossings on each
border between two tiles (``T`` per border, ``T`` the tile side in slots), used by trips between tiles
and by deliveries. Junctions inside a tile's corridors are assumed not to be shared within one phase.
"""

from __future__ import annotations

from functools import lru_cache
import math
from dataclasses import dataclass, field

from .hardware import HardwareModel


def tile_grid(G: int) -> tuple[int, int]:
    """(columns, rows) of a near-square arrangement holding ``G`` tiles."""
    rows = max(1, int(math.isqrt(G)))
    cols = math.ceil(G / rows)
    return cols, rows


def ring_slots(z: int, r: int) -> int:
    """Shelf slots in ring ``r`` around a ``z × z`` zone block."""
    return 4 * (z + 2 * r - 1)


def rings_for(z: int, n_slots: int) -> int:
    """Smallest number of rings holding ``n_slots`` shelf slots."""
    R, have = 0, 0
    while have < n_slots:
        R += 1
        have += ring_slots(z, R)
    return max(R, 1)


@dataclass(frozen=True)
class Slot:
    tile: int
    x: int            # global slot coordinates
    y: int
    m: int            # Manhattan distance in slots to its own tile's zone block


@dataclass
class Chip:
    """Geometry of one tiled chip for one code distance."""

    G: int
    z: int                       # zone side in slots
    R: int                       # rings of shelf slots per tile
    cols: int
    rows: int
    factory_tiles: tuple[int, ...] = ()
    slots: list[list[Slot]] = field(default_factory=list)      # per tile, sorted by m
    _blocks: dict = field(default_factory=dict, repr=False, compare=False)   # zone_block per tile, filled on use

    @property
    def T(self) -> int:
        """Tile side in slots."""
        return self.z + 2 * self.R

    @property
    def entries(self) -> int:
        """Entry junctions of one zone: two rows per slot row, entered from both sides."""
        return 4 * self.z

    def tile_xy(self, t: int) -> tuple[int, int]:
        return t % self.cols, t // self.cols

    def zone_block(self, t: int) -> tuple[int, int, int, int]:
        """Global slot range [x0, x1) × [y0, y1) of tile t's zone."""
        tx, ty = self.tile_xy(t)
        x0, y0 = tx * self.T + self.R, ty * self.T + self.R
        return x0, x0 + self.z, y0, y0 + self.z

    def distance(self, slot: Slot, tile: int) -> int:
        """Manhattan distance in slots from ``slot`` to tile ``tile``'s zone block (at least 1)."""
        if slot.tile == tile and slot.m:      # a shelf slot's distance to its own zone is stored in it
            return slot.m
        block = self._blocks.get(tile)
        if block is None:
            block = self._blocks[tile] = self.zone_block(tile)
        x0, x1, y0, y1 = block
        dx = max(x0 - slot.x, 0, slot.x - (x1 - 1))
        dy = max(y0 - slot.y, 0, slot.y - (y1 - 1))
        return max(1, dx + dy)

    def borders(self, a: int, b: int) -> list[tuple[int, int]]:
        """Tile borders crossed going from tile a to tile b (x first, then y), as sorted tile pairs."""
        ax, ay = self.tile_xy(a)
        bx, by = self.tile_xy(b)
        out, x, y = [], ax, ay
        while x != bx:
            nx = x + (1 if bx > x else -1)
            out.append(tuple(sorted((y * self.cols + x, y * self.cols + nx))))
            x = nx
        while y != by:
            ny = y + (1 if by > y else -1)
            out.append(tuple(sorted((y * self.cols + x, ny * self.cols + x))))
            y = ny
        return out


def build_chip(G: int, z: int, slots_per_tile: int, factory_tiles: int = 0) -> Chip:
    """A chip of ``G`` tiles, each with a ``z × z`` zone and enough rings for ``slots_per_tile``.

    Factory tiles (decision 30) are the ``factory_tiles`` tiles nearest the chip centre.
    """
    if G < 1:
        raise ValueError("G must be at least 1")
    cols, rows = tile_grid(G)
    R = rings_for(z, slots_per_tile)
    chip = Chip(G=G, z=z, R=R, cols=cols, rows=rows)
    for t in range(G):
        tx, ty = chip.tile_xy(t)
        x0, y0 = tx * chip.T, ty * chip.T
        zx0, zx1, zy0, zy1 = chip.zone_block(t)
        tile_slots = []
        for i in range(chip.T):
            for j in range(chip.T):
                x, y = x0 + i, y0 + j
                if zx0 <= x < zx1 and zy0 <= y < zy1:
                    continue
                dx = max(zx0 - x, 0, x - (zx1 - 1))            # Chip.distance, without a temporary slot
                dy = max(zy0 - y, 0, y - (zy1 - 1))
                tile_slots.append(Slot(t, x, y, max(1, dx + dy)))
        tile_slots.sort(key=lambda s: (s.m, s.y, s.x))
        chip.slots.append(tile_slots)
    if factory_tiles:
        cx, cy = (cols - 1) / 2, (rows - 1) / 2
        order = sorted(range(G), key=lambda t: (abs(chip.tile_xy(t)[0] - cx) + abs(chip.tile_xy(t)[1] - cy), t))
        chip.factory_tiles = tuple(sorted(order[:factory_tiles]))
    return chip


@lru_cache(maxsize=4096)
def chip_for(G: int, z: int, slots_per_tile: int, factory_tiles: int = 0) -> Chip:
    """``build_chip``, built once per geometry and shared: the schedulers only read a chip."""
    return build_chip(G, z, slots_per_tile, factory_tiles)


# ---- times ------------------------------------------------------------------------------------

def t_cross(hw: HardwareModel) -> float:
    return hw.t_junction_in + hw.t_junction_out


def t_interval(hw: HardwareModel) -> float:
    """Spacing of consecutive crystals of one patch along a route: the slowest stage."""
    return max(t_cross(hw), hw.t_split, hw.t_merge)


def route_time(hw: HardwareModel, d: int, m: int) -> float:
    """One-way trip of a patch over ``m`` slots (decision 31: crystals pipelined)."""
    k = hw.crystals(d)
    return (hw.t_split + m * d * hw.t_hop + (m + 1) * t_cross(hw) + hw.t_merge
            + (k - 1) * t_interval(hw))


def queue_time(hw: HardwareModel, d: int, patches_through_busiest: int) -> float:
    """Time for ``patches_through_busiest`` patches to pass one junction, crystal by crystal."""
    if patches_through_busiest <= 0:
        return 0.0
    return hw.t_split + hw.t_merge + patches_through_busiest * hw.crystals(d) * t_interval(hw)


def phase_time(hw: HardwareModel, d: int, chip: Chip, distances: list[int], n_through_zone: int,
               border_loads: dict | None = None) -> float:
    """One move phase of one zone: the longest route, or the busiest entry or border, whichever is
    longer (decision 32)."""
    if not distances and not border_loads:
        return 0.0
    # route_time does not decrease with m, so the longest route is the one over the most slots
    t = route_time(hw, d, max(distances)) if distances else 0.0
    t = max(t, queue_time(hw, d, math.ceil(n_through_zone / chip.entries)))
    for n in (border_loads or {}).values():
        t = max(t, queue_time(hw, d, math.ceil(n / chip.T)))
    return t
