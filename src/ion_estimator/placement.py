"""Which tile each patch lives in (v1.2; design decisions 28, 29).

Initial placement: balance patches across the data tiles (a sweep lasts as long as the busiest tile)
and, within that, keep CNOT partners together. A greedy pass takes patches one at a time, each time the
one with the most CNOTs to patches already placed (so placement grows along the interaction graph), and
puts it in the tile where it already has the most CNOT partners, unless that tile is full; ties go to
the least-loaded tile. A tile is full at ``ceil(patches / tiles)`` patches, or
at the patches one visit holds if that is more: spreading patches that already fit in one visit per
tile does not shorten any sweep, it only adds trips between tiles (amendment to decision 28).

During the run patches have a current tile, not a home. For a CNOT between tiles one patch travels to
the other tile's zone (decision 29): the one whose next operation is in the other tile; if neither has
one, the one from the busier tile. After the operation it stays in the tile it visited, unless that
tile would then hold more than ``ceil(mean) + 1`` patches (the balance limit), in which case it
returns.

``placement_window`` (decision 28): with a window of ``W`` operations, the pairs counted are those in
the next ``W`` operations; ``rebalance`` redoes the greedy pass at a window boundary and moves a patch
only when that saves more CNOTs between tiles in the coming window than the one trip it costs.
"""

from __future__ import annotations

import math
from collections import Counter, defaultdict

from .lowering import LogicalOp


def cnot_pairs(ops: list[LogicalOp], start: int = 0, window: int | None = None) -> Counter:
    """CNOT counts per unordered patch pair over ``ops[start:start + window]``."""
    stop = len(ops) if window is None else min(len(ops), start + window)
    pairs: Counter = Counter()
    for op in ops[start:stop]:
        if op.kind == "CNOT":
            a, b = op.patches
            pairs[(min(a, b), max(a, b))] += 1
    return pairs


def greedy_placement(patches: list[int], tiles: list[int], pairs: Counter,
                     current: dict[int, int] | None = None, one_visit: int = 0) -> dict[int, int]:
    """Balanced greedy assignment of ``patches`` to ``tiles``; ``one_visit`` = data patches one visit
    holds next to a tile's permanent helpers (a tile may fill up to it before others are used)."""
    if not tiles:
        raise ValueError("no data tiles")
    weight: dict[int, Counter] = defaultdict(Counter)
    for (a, b), n in pairs.items():
        weight[a][b] += n
        weight[b][a] += n
    order = _growth_order(patches, weight)
    cap = max(math.ceil(len(patches) / len(tiles)), one_visit)
    load = Counter({t: 0 for t in tiles})
    where: dict[int, int] = {}
    for p in order:
        def score(t: int) -> tuple:
            to_partners = sum(n for q, n in weight[p].items() if where.get(q) == t)
            keep = 1 if current and current.get(p) == t else 0
            return (to_partners, keep, -load[t], -t)
        open_tiles = [t for t in tiles if load[t] < cap]
        best = max(open_tiles, key=score)
        where[p] = best
        load[best] += 1
    return where


def _growth_order(patches: list[int], weight: dict[int, Counter]) -> list[int]:
    """Grow along the interaction graph: repeatedly take the unplaced patch with the most CNOTs to those
    already taken. Each connected group starts from its least connected patch (as in Cuthill-McKee), so a
    chain is taken end to end; patches without CNOTs come last."""
    total = {p: sum(weight[p].values()) for p in patches}
    left = set(patches)
    to_placed = Counter()
    order: list[int] = []
    while left:
        grow = [q for q in left if to_placed[q] > 0]
        if grow:
            p = max(grow, key=lambda q: (to_placed[q], -q))
        else:
            p = min(left, key=lambda q: (total[q] == 0, total[q], q))
        order.append(p)
        left.discard(p)
        for q, n in weight[p].items():
            if q in left:
                to_placed[q] += n
    return order


def cross_tile_cnots(pairs: Counter, where: dict[int, int]) -> int:
    return sum(n for (a, b), n in pairs.items() if where.get(a) != where.get(b))


def rebalance(patches: list[int], tiles: list[int], pairs: Counter,
              current: dict[int, int], one_visit: int = 0) -> dict[int, int]:
    """Placement for the next window: the greedy answer, but a patch moves only if it saves more
    CNOTs between tiles than the single trip the move costs."""
    proposal = greedy_placement(patches, tiles, pairs, current, one_visit)
    out = dict(current)
    for p in patches:
        new, old = proposal[p], current.get(p, proposal[p])
        if new == old:
            continue
        partners = [(q, n) for (a, b), n in pairs.items() for q in ((b,) if a == p else (a,) if b == p else ())]
        saved = sum(n for q, n in partners if proposal.get(q) == new) - sum(n for q, n in partners
                                                                            if current.get(q) == old)
        if saved > 1:
            out[p] = new
    return out


def traveller(op: LogicalOp, next_partner_tile: dict[int, int | None], tile_of: dict[int, int],
              load: Counter) -> int:
    """Which patch of a CNOT between tiles travels (decision 29)."""
    a, b = op.patches
    ta, tb = tile_of[a], tile_of[b]
    if next_partner_tile.get(a) == tb:
        return a
    if next_partner_tile.get(b) == ta:
        return b
    return a if (load[ta], -ta) >= (load[tb], -tb) else b


def may_stay(dest: int, load: Counter) -> bool:
    """Balance limit (decision 28): the destination may hold at most ceil(mean) + 1 patches after
    the move."""
    mean = sum(load.values()) / max(len(load), 1)
    return load[dest] + 1 <= math.ceil(mean) + 1
