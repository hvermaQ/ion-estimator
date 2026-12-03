#!/usr/bin/env python3
"""Plot a batch's space-time trade-off: each circuit's frontier (peak qubits against runtime), one line
per hardware generation.

    .venv/bin/python scripts/plot_frontiers.py runs/results/<run folder>

Reads summary/frontier_points.csv (scripts/summarize_runs.py) and writes summary/frontiers.png: one
panel per circuit. A generation with a single frontier point shows as one marker (no trade-off there).
"""

from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

# Generation is ordered, so it takes one hue, light to dark (the dataviz reference blue ramp, from the
# step that still clears the light surface); later generations are darker.
RAMP = ["#86b6ef", "#6da7ec", "#5598e7", "#2a78d6", "#1c5cab", "#104281", "#0d366b"]
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"


def fmt_t(t: float, _=None) -> str:
    return f"{t:g} s" if t >= 1 else f"{t * 1e3:g} ms"


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__)
        return 2
    run = Path(argv[1])
    pts: dict[str, dict[int, set]] = defaultdict(lambda: defaultdict(set))
    for r in csv.DictReader(open(run / "summary" / "frontier_points.csv", encoding="utf-8")):
        if r["generation"] != "":
            pts[r["circuit"]][int(r["generation"])].add((int(r["peak_qubits"]), float(r["runtime_s"])))
    circuits = sorted(pts)
    gens = sorted({g for c in pts.values() for g in c})
    # the darkest steps go to the latest generations
    color = {g: RAMP[len(RAMP) - len(gens) + i] if len(gens) <= len(RAMP) else RAMP[i % len(RAMP)]
             for i, g in enumerate(gens)}

    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": GRID, "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "text.color": INK})
    ncol = min(4, len(circuits))
    nrow = math.ceil(len(circuits) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.5 * ncol, 3.1 * nrow + 0.9), facecolor=SURFACE, squeeze=False)
    for ax, c in zip(axes.flat, circuits):
        ax.set_facecolor(SURFACE)
        for g in gens:
            front = sorted(pts[c].get(g, ()))
            if not front:
                continue
            qs, ts = zip(*front)
            ax.plot(qs, ts, color=color[g], marker="o", markersize=5.5, linewidth=2,
                    markeredgecolor=SURFACE, markeredgewidth=1.0, zorder=3, label=f"generation {g}")
            ax.annotate(str(g), (qs[0], ts[0]), xytext=(-9, 0), textcoords="offset points",
                        fontsize=8, color=INK2, va="center", ha="right")
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(FuncFormatter(fmt_t))
        ax.yaxis.set_minor_formatter(NullFormatter())
        lo, hi = ax.get_xlim()
        ax.set_xlim(lo - 0.12 * (hi - lo) - 6, hi + 0.06 * (hi - lo) + 4)
        ax.set_title(c, loc="left", fontsize=10.5, color=INK)
        ax.grid(True, which="major", color=GRID, linewidth=0.8, zorder=0)
        ax.tick_params(length=0)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    for ax in axes.flat[len(circuits):]:
        ax.set_visible(False)
    for row in axes:
        row[0].set_ylabel("runtime, log scale")
    for ax in axes.flat[:len(circuits)]:
        ax.set_xlabel("peak physical qubits")
    handles = [plt.Line2D([], [], color=color[g], marker="o", markersize=5.5, linewidth=2,
                          markeredgecolor=SURFACE, label=f"generation {g}") for g in gens]
    fig.legend(handles=handles, loc="lower center", ncol=len(gens), frameon=False, fontsize=9)
    fig.suptitle(f"{run.name}: space-time trade-off per circuit (frontier points; the number at each "
                 "line's left end is the generation)", x=0.01, ha="left", fontsize=11.5, color=INK)
    fig.tight_layout(rect=(0, 0.05, 1, 0.95))
    out = run / "summary" / "frontiers.png"
    fig.savefig(out, dpi=160, facecolor=SURFACE)
    print(f"written: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
