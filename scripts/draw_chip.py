#!/usr/bin/env python3
"""Draw the chip as the v1.1 model assumes it: one gate zone at the centre of a square grid of
junctions and segments, with every live patch stored on the shelves around it.

    .venv/bin/python scripts/draw_chip.py   # figures/architecture/chip_one_zone and chip_tiles_proposal
    .venv/bin/python scripts/draw_chip.py --result outputs/<run>.json     # one chip per frontier point
    .venv/bin/python scripts/draw_chip.py --gallery configs/hardware/qccd_2029_apollo_roadmap.yaml --d 5

A chip's layout depends on its blueprint only (zone size, tiles, factory placement and footprint;
design decision 49), so the last two draw it from layout.py without scheduling anything: per frontier
point of a result file (figures/chips/<result>/), or as a gallery for one hardware file
(figures/chips/gallery__<hardware>/: patches per visit × tile count × helper placement).

Schematic. Junctions sit only where corridors cross and where a storage or zone row joins a corridor:
shelves only store (no QEC there), and re-pairing inside the zone is a shift along a row (split, shift,
merge, re-cool), so neither needs a junction. The model counts a trip as about d·√N segment hops
(N live patches) plus junctions_per_trip junction crossings, and does not track the route.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))
import nb_style as S  # noqa: E402

PITCH = 3                # grid cells per slot: a 2-cell patch region plus a 1-cell corridor
SIDE = 4                 # 4 × 4 slot positions; the central 2 × 2 is the zone
N = PITCH * SIDE         # grid cells per side

KIND = {   # label prefix -> (colour, description)
    "D": (S.SLOTS[0], "D: data patch"),
    "F": (S.SLOTS[2], "F: magic-state factory"),
    "T": (S.SLOTS[3], "T: magic state in stock"),
    "Y": (S.SLOTS[6], "Yp: Y-state preparation; Y: Y state in stock"),
}
# outer ring of 12 slots, clockwise from top-left: (column, row), row 0 at top
RING = [(0, 0), (1, 0), (2, 0), (3, 0), (3, 1), (3, 2), (3, 3), (2, 3), (1, 3), (0, 3), (0, 2), (0, 1)]
LABELS = ["D1", "D2", "D3", "D4", "F1", "T", "D5", "D6", "Y", "Yp", "F2", "D7"]


def slot_box(col: int, row: int) -> tuple[float, float, float]:
    """Lower-left corner and side of the patch region in a slot (y up)."""
    x = col * PITCH + 0.5
    y = (SIDE - 1 - row) * PITCH + 0.5
    return x, y, PITCH - 1.0


def rounded(ax, x, y, w, h, col, alpha, lw, ls="-", r=0.2, z=3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=col, ec="none",
                                alpha=alpha, zorder=z))
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc="none", ec=col,
                                lw=lw, ls=ls, zorder=z + 1))


def draw() -> plt.Figure:
    S.apply_style()
    fig, ax = plt.subplots(figsize=(11, 8.4))
    ax.set_aspect("equal")
    ax.axis("off")

    # corridors: segments on every PITCH line, stopping at the zone's edge
    seg = dict(color=S.AXIS, lw=2.2, zorder=1, solid_capstyle="butt")
    zlo, zhi = PITCH, 3 * PITCH
    junctions = set()
    for k in range(0, N + 1, PITCH):
        if zlo < k < zhi:                                  # line through the zone: skip its inside
            for a, b in ((0, zlo), (zhi, N)):
                ax.plot([a, b], [k, k], **seg); ax.plot([k, k], [a, b], **seg)
        else:
            ax.plot([0, N], [k, k], **seg); ax.plot([k, k], [0, N], **seg)
    for i in range(0, N + 1, PITCH):
        for j in range(0, N + 1, PITCH):
            if not (zlo < i < zhi and zlo < j < zhi):
                junctions.add((i, j))
    # storage rows: two straight segments per slot, joining the corridors at their ends
    for c, r in RING:
        x0, y0 = c * PITCH, (SIDE - 1 - r) * PITCH
        for yy in (y0 + 1, y0 + 2):
            ax.plot([x0, x0 + PITCH], [yy, yy], **seg)
            junctions.update({(x0, yy), (x0 + PITCH, yy)})
    # zone rows: straight segments across the zone, no junction inside (re-pairing is a shift)
    for yy in (zlo + 1, zlo + 2, zhi - 2, zhi - 1):
        ax.plot([zlo, zhi], [yy, yy], **seg)
        junctions.update({(zlo, yy), (zhi, yy)})
    for (i, j) in junctions:
        ax.plot(i, j, marker="+", ms=7, mew=2, color=S.INK_2, zorder=2)

    # gate zone: the central 2 × 2 slots
    z0, z1 = PITCH + 0.35, 3 * PITCH - 0.35
    rounded(ax, z0, z0, z1 - z0, z1 - z0, S.SLOTS[1], 0.14, 2.6, r=0.35)
    for c, r in ((1, 1), (2, 1), (1, 2), (2, 2)):          # room for 4 patches (S = 200 at d = 5)
        x, y, w = slot_box(c, r)
        ax.add_patch(Rectangle((x, y), w, w, fc="none", ec=S.SLOTS[1], lw=1.2, ls=(0, (3, 3)), zorder=4))
    mid = 2 * PITCH
    ax.text(mid, mid + 0.2, "GATE ZONE", ha="center", va="bottom", fontsize=12.5, fontweight="bold",
            color=S.INK, zorder=7, bbox=dict(boxstyle="round,pad=0.3", fc=S.SURFACE, ec="none"))
    ax.text(mid, mid - 0.15, "S ions, with lasers for gates and readout\n(S = 200 holds 4 patches at d = 5)",
            ha="center", va="top", fontsize=8.8, color=S.INK_2, zorder=7, linespacing=1.4,
            bbox=dict(boxstyle="round,pad=0.3", fc=S.SURFACE, ec="none"))

    # live patches on the shelves, each with its ions in short rows along the segments
    for (c, r), lab in zip(RING, LABELS):
        x, y, w = slot_box(c, r)
        col = KIND[lab[0]][0]
        rounded(ax, x, y, w, w, col, 0.16, 1.8)
        for yy in (y + 0.5, y + 1.5):
            for xx in (x + 0.25, x + 0.4, x + 1.6, x + 1.75):
                ax.plot(xx, yy, "o", ms=3.4, color=col, mec=S.SURFACE, mew=0.5, zorder=5)
        ax.text(x + w / 2, y + w / 2, lab, ha="center", va="center", fontsize=11, fontweight="bold",
                color=S.INK, zorder=6, bbox=dict(boxstyle="round,pad=0.15", fc=S.SURFACE, ec="none", alpha=0.85))

    # one trip: D1 leaves along the corridor and enters the zone through a junction
    x1, y1, w1 = slot_box(0, 0)
    path = [(x1 + w1, y1 + 1.5), (PITCH, y1 + 1.5), (PITCH, 3 * PITCH - 1), (PITCH + 1.0, 3 * PITCH - 1)]
    for k, (a, b) in enumerate(zip(path[:-1], path[1:])):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>" if k == len(path) - 2 else "-", mutation_scale=15,
                                     lw=2.8, color=S.INK, zorder=8, shrinkA=0, shrinkB=0))
    ax.plot(PITCH, 3 * PITCH - 1, "s", ms=12, mfc=S.SURFACE, mec=S.INK, mew=2.2, zorder=9)
    ax.text(PITCH - 0.35, 3 * PITCH + 1.35, "1", ha="center", va="center", fontsize=10, fontweight="bold",
            color=S.SURFACE, zorder=10, bbox=dict(boxstyle="circle,pad=0.25", fc=S.INK, ec="none"))

    # legend and notes, right of the chip
    lx, top = N + 0.8, N - 0.2
    ax.text(lx, top, "1", ha="center", va="center", fontsize=10, fontweight="bold", color=S.SURFACE,
            bbox=dict(boxstyle="circle,pad=0.25", fc=S.INK, ec="none"))
    ax.text(lx + 0.6, top, "One visit's trip, there and back: segment hops\n"
            "along a corridor into the zone (square = entry).\n"
            "It crosses 3 junctions here; the model charges\n"
            "d·√N hops and junctions_per_trip (1) crossings.",
            va="center", fontsize=9, color=S.INK, linespacing=1.4)
    rows = [("+", "junction: where corridors cross or a row joins\na corridor; one ion (or crystal) at a time"),
            ("—", "segment: a straight trap; ions sit in short\nrows and shuttle along it"),
            ("o", "ion. Shelf and zone rows have no junction\ninside: no QEC on shelves, and zone\n"
                  "re-pairing is a shift along the row")]
    for k, (m, text) in enumerate(rows):
        yy = top - 2.0 - k * 1.05
        if m == "—":
            ax.plot([lx - 0.25, lx + 0.25], [yy, yy], color=S.AXIS, lw=2.6)
        else:
            ax.plot(lx, yy, marker=m, ms=9 if m == "+" else 5, mew=2.2, ls="",
                    color=S.INK_2 if m == "+" else S.SLOTS[0])
        ax.text(lx + 0.6, yy, text, va="center", fontsize=9, color=S.INK_2, linespacing=1.3)
    for k, (lab, (col, desc)) in enumerate(KIND.items()):
        yy = top - 5.3 - k * 0.6
        rounded(ax, lx - 0.25, yy - 0.18, 0.5, 0.36, col, 0.3, 1.4, r=0.06, z=1)
        ax.text(lx + 0.6, yy, desc, va="center", fontsize=9, color=S.INK_2)
    ax.text(lx - 0.25, top - 8.0,
            "A visit, for the patches in the zone:\n"
            r"   load $\rightarrow$ cool $\rightarrow$ 4 CNOT layers, ions re-paired" "\n"
            r"   before each $\rightarrow$ measure, reset $\rightarrow$ unload" "\n\n"
            "A sweep: enough visits for every live patch,\n"
            "factories and stock included, to get one QEC\n"
            "round. Here 12 patches, 4 per visit: 3 visits.",
            va="top", fontsize=9, color=S.INK, linespacing=1.5)

    ax.set_xlim(-0.4, N + 7.2)
    ax.set_ylim(-0.4, N + 0.6)
    ax.set_title("The chip as v1.1 models it: one gate zone, every live patch on the shelves around it",
                 loc="left", fontsize=12)
    fig.tight_layout()
    return fig


# ------------------------------------------------------------------------------------------------
# v1.2 proposal: the chip tiled into G tiles, each one zone with a ring of shelf slots around it
# ------------------------------------------------------------------------------------------------

TILE = 4                       # slots per tile side: central 2 × 2 zone, ring of 12 shelf slots
TILES = 2                      # tiles per chip side (G = 4)
SIDE_T = TILE * TILES          # slots per chip side
N_T = PITCH * SIDE_T           # cells per chip side
# Per tile, in RING order ("" = free shelf slot). Helpers sit in side slots next to the zone: the
# magic-state stock T right beside its factory F (positions 4, 5) and the Y stock right beside its
# preparation unit Yp (7, 8). Corners are a step farther from the zone, so they hold data or stay free.
TILE_LABELS = {
    (0, 0): ["D1", "D2", "D3", "D4", "F1", "T", "", "Yp", "Y", "D6", "D5", ""],
    (1, 0): ["D7", "D8", "", "", "F2", "T", "", "Yp", "Y", "D10", "D9", ""],
    (0, 1): ["D11", "", "D12", "", "F3", "T", "", "Yp", "Y", "D13", "", ""],
    (1, 1): ["", "D14", "", "", "F4", "T", "", "Yp", "Y", "D15", "", ""],
}


# Option B: tile B is a factory tile (factories F with their stock T); data tiles keep Y preparation and
# slots for delivered magic states. Tile D's T slot is empty: a delivered state is arriving (trip 3).
TILE_LABELS_B = {
    (0, 0): ["D1", "D2", "D3", "D4", "D7", "T", "", "Yp", "Y", "D6", "D5", ""],
    (1, 0): ["T", "F1", "F2", "T", "F3", "F4", "T", "F5", "F6", "T", "", ""],
    (0, 1): ["D8", "", "D9", "", "D10", "T", "", "Yp", "Y", "D11", "", ""],
    (1, 1): ["", "D12", "", "", "D13", "", "", "Yp", "Y", "D14", "", ""],
}


def _slot_xy(c: int, r: int) -> tuple[float, float]:
    """Lower-left cell coordinates of chip slot (c, r), r = 0 at the top."""
    return c * PITCH, (SIDE_T - 1 - r) * PITCH


def _zone_rect(tx: int, ty: int) -> tuple[float, float, float, float]:
    x0, _ = _slot_xy(tx * TILE + 1, 0)
    _, y0 = _slot_xy(0, ty * TILE + 2)
    return x0, y0, x0 + 2 * PITCH, y0 + 2 * PITCH


def draw_tiles(variant: str = "per_tile") -> plt.Figure:
    labels_by_tile = TILE_LABELS if variant == "per_tile" else TILE_LABELS_B
    factory_tiles = {t for t, labs in labels_by_tile.items() if all(l[:1] in ("F", "T", "") for l in labs)}
    S.apply_style()
    fig, ax = plt.subplots(figsize=(13, 9.6))
    ax.set_aspect("equal")
    ax.axis("off")
    seg = dict(color=S.AXIS, lw=2, zorder=1, solid_capstyle="butt")
    zones = [_zone_rect(tx, ty) for tx in range(TILES) for ty in range(TILES)]

    def cut(lo, hi, holes):          # [lo, hi] minus open intervals
        pts, cur = [], lo
        for a, b in sorted(holes):
            if a > cur:
                pts.append((cur, a))
            cur = max(cur, b)
        if cur < hi:
            pts.append((cur, hi))
        return pts

    junctions = set()
    for k in range(0, N_T + 1, PITCH):
        for a, b in cut(0, N_T, [(x0, x1) for x0, y0, x1, y1 in zones if y0 < k < y1]):
            ax.plot([a, b], [k, k], **seg)
        for a, b in cut(0, N_T, [(y0, y1) for x0, y0, x1, y1 in zones if x0 < k < x1]):
            ax.plot([k, k], [a, b], **seg)
    for i in range(0, N_T + 1, PITCH):
        for j in range(0, N_T + 1, PITCH):
            if not any(x0 < i < x1 and y0 < j < y1 for x0, y0, x1, y1 in zones):
                junctions.add((i, j))

    # zones
    for (tx, ty), (x0, y0, x1, y1) in zip([(a, b) for a in range(TILES) for b in range(TILES)], zones):
        rounded(ax, x0 + 0.35, y0 + 0.35, x1 - x0 - 0.7, y1 - y0 - 0.7, S.SLOTS[1], 0.14, 2.4, r=0.35)
        for yy in (y0 + 1, y0 + 2, y1 - 2, y1 - 1):
            ax.plot([x0, x1], [yy, yy], **seg)
            junctions.update({(x0, yy), (x1, yy)})
        name = "ABCD"[ty * TILES + tx]
        zlab = f"FACTORY\nZONE {name}" if (tx, ty) in factory_tiles else f"ZONE {name}\n(S ions)"
        ax.text((x0 + x1) / 2, (y0 + y1) / 2, zlab, ha="center", va="center", fontsize=10.5,
                fontweight="bold", color=S.INK, zorder=7, linespacing=1.3,
                bbox=dict(boxstyle="round,pad=0.3", fc=S.SURFACE, ec="none"))

    # shelf slots
    for (tx, ty), labels in labels_by_tile.items():
        for (lc, lr), lab in zip(RING, labels):
            c, r = tx * TILE + lc, ty * TILE + lr
            x, y = _slot_xy(c, r)
            for yy in (y + 1, y + 2):
                ax.plot([x, x + PITCH], [yy, yy], **seg)
                junctions.update({(x, yy), (x + PITCH, yy)})
            bx, by, w = x + 0.5, y + 0.5, PITCH - 1.0
            if not lab:
                ax.add_patch(Rectangle((bx, by), w, w, fc="none", ec=S.MUTED, lw=1, ls=(0, (2, 3)), zorder=3))
                continue
            col = KIND[lab[0]][0]
            rounded(ax, bx, by, w, w, col, 0.16, 1.6)
            for yy in (by + 0.5, by + 1.5):
                for xx in (bx + 0.25, bx + 0.4, bx + 1.6, bx + 1.75):
                    ax.plot(xx, yy, "o", ms=3, color=col, mec=S.SURFACE, mew=0.5, zorder=5)
            ax.text(bx + w / 2, by + w / 2, lab, ha="center", va="center", fontsize=9.5, fontweight="bold",
                    color=S.INK, zorder=6, bbox=dict(boxstyle="round,pad=0.12", fc=S.SURFACE, ec="none", alpha=0.85))
    for (i, j) in junctions:
        ax.plot(i, j, marker="+", ms=6, mew=1.8, color=S.INK_2, zorder=2)

    # tile boundaries
    for k in range(TILE * PITCH, N_T, TILE * PITCH):
        ax.plot([k, k], [-0.6, N_T + 0.6], color=S.INK_2, lw=1.4, ls=(0, (6, 4)), zorder=6)
        ax.plot([-0.6, N_T + 0.6], [k, k], color=S.INK_2, lw=1.4, ls=(0, (6, 4)), zorder=6)
    for tx in range(TILES):                     # top tiles labelled above the chip, bottom tiles below
        for ty in (0, TILES - 1):
            x, _ = _slot_xy(tx * TILE, 0)
            yy, va = (N_T + 0.35, "bottom") if ty == 0 else (-0.35, "top")
            ax.text(x + 0.1, yy, f"tile {'ABCD'[ty * TILES + tx]}", fontsize=9.5, color=S.INK_2, va=va,
                    fontweight="bold")

    def trip(path, num, label_at):
        for k, (a, b) in enumerate(zip(path[:-1], path[1:])):
            ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>" if k == len(path) - 2 else "-", mutation_scale=14,
                                         lw=2.6, color=S.INK, zorder=8, shrinkA=0, shrinkB=0))
        ax.text(*label_at, str(num), ha="center", va="center", fontsize=9.5, fontweight="bold", color=S.SURFACE,
                zorder=10, bbox=dict(boxstyle="circle,pad=0.25", fc=S.INK, ec="none"))

    # 1: D1 into its own zone A
    trip([(2.5, 23), (3, 23), (3, 20), (4.0, 20)], 1, (1.8, 20.6))
    lx, top = N_T + 1.2, N_T - 0.5
    notes = [("1", "A trip inside a tile: the patch goes to its own\ntile's zone (a few hops, 2-3 junctions).")]
    if variant == "per_tile":
        # 2: D4 (tile A) to zone B, for a CNOT with a tile-B patch
        trip([(11.5, 22), (12, 22), (12, 21), (15, 21), (15, 20), (16.0, 20)], 2, (13.5, 20.2))
        notes.append(("2", "A CNOT partner in another tile: one patch goes\nto the other tile's zone along the shared\n"
                           "corridor (more hops and junctions, and it\nmeets other traffic there)."))
    else:
        # 3: a finished magic state from the factory tile B to the empty stock slot of data tile D
        trip([(23.5, 13), (24, 13), (24, 5), (23.6, 5)], 3, (22.5, 9.0))
        notes.append(("3", "Delivery: a finished magic state moves from the\nfactory tile to a stock slot in the tile that\n"
                           "will use it, ahead of time, so the T gadget\ndoes not wait for this trip."))
    yy = top
    for num, text in notes:
        ax.text(lx, yy, num, ha="center", va="top", fontsize=9.5, fontweight="bold", color=S.SURFACE,
                bbox=dict(boxstyle="circle,pad=0.25", fc=S.INK, ec="none"))
        ax.text(lx + 0.7, yy + 0.25, text, va="top", fontsize=9, color=S.INK, linespacing=1.4)
        yy -= 3.0 if num == "1" else 4.2
    if variant == "per_tile":
        body = ("Tile = one zone of S ions + the shelf slots\naround it. G tiles in a grid (here G = 4).\n"
                "Each zone serves its own tile's patches; the\ntiles run their visits at the same time, so a\n"
                "sweep lasts as long as the slowest tile.\n\nOption A: helpers in every tile, next to the\n"
                "zone: factory F with its stock T beside it, Y\npreparation Yp with its stock Y beside it.\n"
                "Dashed slot: free shelf space.")
    else:
        body = ("Option B: tile B is a factory tile. Its zone\nserves only factories F and their stock T.\n"
                "Data tiles keep Y preparation (Yp, Y) and\nslots for delivered magic states (T); their\n"
                "sweeps carry no factory rounds.\n\nA 15-to-1 factory would fill 16 slots, so a\n"
                "factory tile would hold one of them.\nDashed slot: free shelf space.")
    ax.text(lx - 0.3, yy, body, va="top", fontsize=9, color=S.INK, linespacing=1.45)
    for k, (lab, (col, desc)) in enumerate(KIND.items()):
        y2 = yy - 8.6 - k * 0.75
        rounded(ax, lx - 0.25, y2 - 0.22, 0.5, 0.44, col, 0.3, 1.4, r=0.06, z=1)
        ax.text(lx + 0.6, y2, desc, va="center", fontsize=9, color=S.INK_2)

    ax.set_xlim(-0.8, N_T + 9.5)
    ax.set_ylim(-1.4, N_T + 1.4)
    title = ("v1.2 tiled chip, option A: every tile has its own factory and Y preparation" if variant == "per_tile"
             else "v1.2 tiled chip, option B: a factory tile (B) supplies magic states to the data tiles")
    ax.set_title(title, loc="left", fontsize=12)
    fig.tight_layout()
    return fig


# ------------------------------------------------------------------------------------------------
# Checkpoint: the chip as layout.py builds it (the geometry the tiled scheduler uses)
# ------------------------------------------------------------------------------------------------

def draw_from_layout(G: int = 4, ppz: int = 4, slots_per_tile: int = 12, factory_tiles: int = 0,
                     reserved: int = 0, reserved_factory: int = 0, title: str | None = None) -> plt.Figure:
    """Every slot coloured by its distance m (in slots) to its own tile's zone, zones and factory tiles
    marked, as built by layout.build_chip. ppz = patches one visit holds (S // (2d²-1)).
    ``reserved`` (``reserved_factory`` in factory tiles): the slots nearest each zone kept for factory
    and Y-preparation patches, outlined; a stored state takes any free slot."""
    sys.path.insert(0, str(ROOT / "src"))
    import math
    from ion_estimator.layout import build_chip
    z = math.isqrt(ppz - 1) + 1
    chip = build_chip(G, z, slots_per_tile, factory_tiles)
    S.apply_style()
    fig, ax = plt.subplots(figsize=(9.5, 8.2))
    ax.set_aspect("equal"); ax.axis("off")
    W, H = chip.cols * chip.T, chip.rows * chip.T
    shades = {1: S.SLOTS[0], 2: S.SLOTS[2], 3: S.SLOTS[3], 4: S.SLOTS[4]}
    for t in range(G):
        for sl in chip.slots[t]:
            col = shades.get(sl.m, S.MUTED)
            y = H - 1 - sl.y
            ax.add_patch(Rectangle((sl.x + 0.08, y + 0.08), 0.84, 0.84, fc=col, ec=col, alpha=0.35, lw=1))
            ax.text(sl.x + 0.5, y + 0.5, str(sl.m), ha="center", va="center", fontsize=8, color=S.INK)
        n_res = reserved_factory if t in chip.factory_tiles else reserved
        for sl in chip.slots[t][:n_res]:
            ax.add_patch(Rectangle((sl.x + 0.08, H - 1 - sl.y + 0.08), 0.84, 0.84, fc="none", ec=S.INK, lw=1.6))
        x0, x1, y0, y1 = chip.zone_block(t)
        fac = t in chip.factory_tiles
        ax.add_patch(Rectangle((x0 + 0.05, H - y1 + 0.05), x1 - x0 - 0.1, y1 - y0 - 0.1, fc=S.SLOTS[1], alpha=0.18,
                               ec=S.SLOTS[1], lw=2))
        ax.text((x0 + x1) / 2, H - (y0 + y1) / 2, ("factory\nzone " if fac else "zone ") + str(t), ha="center",
                va="center", fontsize=9, fontweight="bold", color=S.INK)
        tx, ty = chip.tile_xy(t)
        ax.add_patch(Rectangle((tx * chip.T, H - (ty + 1) * chip.T), chip.T, chip.T, fc="none", ec=S.INK_2, lw=1.2,
                               ls=(0, (5, 3))))
    for k in range(W + 1):
        ax.plot([k, k], [0, H], color=S.AXIS, lw=0.6, zorder=0)
    for k in range(H + 1):
        ax.plot([0, W], [k, k], color=S.AXIS, lw=0.6, zorder=0)
    ax.set_xlim(-0.5, W + 0.5); ax.set_ylim(-1.2, H + 0.5)
    ax.text(0, -0.7, f"G = {G} tiles ({chip.cols} × {chip.rows}), zone {z} × {z} slots, {chip.R} ring(s), tile side "
            f"{chip.T} slots, {chip.entries} zone entries; number in a slot = m, its distance to its zone "
            f"(trip: m·d hops, m + 1 junctions)", fontsize=8.5, color=S.INK_2)
    if reserved or reserved_factory:
        ax.text(0, -1.1, "outlined: slots kept for factory and Y-preparation patches (largest phase); "
                "data patches and stored states use the others", fontsize=8.5, color=S.INK_2)
    ax.set_title(title or "The chip as layout.py builds it (geometry used by the tiled scheduler)", loc="left",
                 fontsize=11)
    fig.tight_layout()
    return fig


def draw_blueprint(bp: dict, title: str) -> plt.Figure:
    """The chip a frontier point needs (its ``blueprint`` in a result file)."""
    G = bp["tiles"] if isinstance(bp["tiles"], int) else 1
    return draw_from_layout(G=G, ppz=max(1, int(bp["zone_patches"])),
                            slots_per_tile=max(1, int(bp.get("slots_per_tile", 1))),
                            factory_tiles=int(bp.get("factory_tiles", 0)) if G > 1 else 0,
                            reserved=int(bp.get("reserved_slots", 0)),
                            reserved_factory=int(bp.get("reserved_slots_factory_tile", 0)), title=title)


def draw_result(path: Path) -> list[Path]:
    """One chip per frontier point of a result file, under figures/chips/<result name>/."""
    import json
    data = json.loads(Path(path).read_text())
    out = []
    for i, p in enumerate(data["frontier"]):
        bp = p["blueprint"]
        title = (f"{data['circuit']} on {data['hardware']}: d = {p['d']}, zone of {bp['zone_patches']} patches, "
                 f"{bp['tiles']} tile(s), {p['F_T']} × {bp['factory_design'] or 'no factory'}, {p['F_Y']} Y unit(s)")
        fig = draw_blueprint(bp, title)
        out.append(S.save(fig, f"point{i:02d}_d{p['d']}_FT{p['F_T']}_FY{p['F_Y']}", f"chips/{Path(path).stem}"))
        plt.close(fig)
    return out


def draw_gallery(hardware: Path, d: int, slots_per_tile: int = 12) -> list[Path]:
    """Chips a hardware file allows at distance ``d``: patches per visit × tile count × helper placement."""
    sys.path.insert(0, str(ROOT / "src"))
    from ion_estimator.config import load_hardware
    cfg = load_hardware(hardware)
    ion = 2 * d * d - 1
    largest = max(1, int(cfg.values["S"] // ion)) if "S" in cfg.values else 8
    out = []
    for m in sorted({x for x in (2, 4, 8, largest) if x <= largest}):
        for G in [g for g in dict.fromkeys([1, *cfg.G_bracket]) if isinstance(g, int)]:
            for ft in ((0, 1) if G > 1 else (0,)):
                title = (f"{cfg.name}, d = {d}: zone of {m} patches ({m * ion} ions), {G} tile(s), "
                         + ("1 factory tile" if ft else "helpers in every tile"))
                fig = draw_from_layout(G=G, ppz=m, slots_per_tile=slots_per_tile, factory_tiles=ft,
                                       reserved=2, reserved_factory=4 if ft else 0, title=title)
                out.append(S.save(fig, f"m{m}_G{G}_{'factory_tiles' if ft else 'per_tile'}",
                                  f"chips/gallery__{Path(hardware).stem}_d{d}"))
                plt.close(fig)
    return out


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--result", help="a result JSON: draw the chip of each frontier point")
    ap.add_argument("--gallery", help="a hardware file: draw the chips it allows")
    ap.add_argument("--d", type=int, default=5, help="distance for the gallery")
    a = ap.parse_args()
    if a.result or a.gallery:
        paths = draw_result(Path(a.result)) if a.result else draw_gallery(Path(a.gallery), a.d)
        for p in paths:
            print("written", p)
        return 0
    out = S.save(draw(), "chip_one_zone", "architecture")
    print("written", out)
    out = S.save(draw_tiles("per_tile"), "chip_tiles_proposal", "architecture")
    print("written", out)
    out = S.save(draw_tiles("factory_tiles"), "chip_tiles_factory_tiles", "architecture")
    print("written", out)
    out = S.save(draw_from_layout(G=4, ppz=4, slots_per_tile=12, factory_tiles=1), "chip_from_layout_G4", "architecture")
    print("written", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
