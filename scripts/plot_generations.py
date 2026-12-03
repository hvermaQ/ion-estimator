#!/usr/bin/env python3
"""Plot a batch's results by hardware generation: fastest runtime and smallest peak qubits per circuit.

    .venv/bin/python scripts/plot_generations.py runs/results/<run folder>

Reads summary/jobs.csv (scripts/summarize_runs.py) and writes summary/generations.png: two panels, one
measure each. Circuits with no accepted point at a generation have no marker there.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# categorical slots in fixed order, light surface (the dataviz reference palette); a marker per series
# and a direct label at each line's end, so identity never rests on color alone
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "<"]
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__)
        return 2
    run = Path(argv[1])
    rows = list(csv.DictReader(open(run / "summary" / "jobs.csv", encoding="utf-8")))
    data: dict[str, dict[int, tuple[float, float]]] = {}
    for r in rows:
        if r["generation"] == "" or not r.get("fastest_runtime_s"):
            data.setdefault(r["circuit"], {})
            continue
        data.setdefault(r["circuit"], {})[int(r["generation"])] = (float(r["fastest_runtime_s"]),
                                                                  float(r["smallest_qubits"]))
    gens = sorted({int(r["generation"]) for r in rows if r["generation"] != ""})
    circuits = sorted(data)[:len(COLORS)]

    plt.rcParams.update({"font.size": 10, "axes.edgecolor": GRID, "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "text.color": INK})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), facecolor=SURFACE)
    panels = [(0, "Fastest frontier point: runtime", "runtime (s), log scale", True),
              (1, "Smallest frontier point: peak physical qubits", "peak physical qubits", False)]
    for ax, (col, title, ylabel, log) in zip(axes, panels):
        ax.set_facecolor(SURFACE)
        ends = []
        for i, c in enumerate(circuits):
            xs = [g for g in gens if g in data[c]]
            ys = [data[c][g][col] for g in xs]
            if not xs:
                continue
            ax.plot(xs, ys, color=COLORS[i], marker=MARKERS[i], markersize=6, linewidth=2,
                    markeredgecolor=SURFACE, markeredgewidth=1.2, label=c, zorder=3)
            ends.append((ys[-1], c))
        if log:
            ax.set_yscale("log")
        # direct labels at the line ends, nudged apart where lines end close together
        ends.sort()
        placed: list[float] = []
        for y, c in ends:
            lo = placed[-1] * 1.22 if (log and placed) else (placed[-1] + 0.045 * (ax.get_ylim()[1] - ax.get_ylim()[0]) if placed else y)
            yy = max(y, lo) if placed else y
            placed.append(yy)
            ax.annotate(c, (gens[-1], y), xytext=(gens[-1] + 0.18, yy), fontsize=8.5, color=INK2, va="center",
                        arrowprops=dict(arrowstyle="-", color=GRID, lw=0.8) if abs(yy - y) > 1e-12 else None)
        ax.set_xlim(gens[0] - 0.3, gens[-1] + 1.6)
        ax.set_xticks(gens)
        ax.set_xlabel("hardware generation")
        ax.set_ylabel(ylabel)
        ax.set_title(title, loc="left", fontsize=11, color=INK)
        ax.grid(True, which="major", color=GRID, linewidth=0.8, zorder=0)
        ax.grid(False, which="minor")
        ax.tick_params(length=0)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    none = [g for g in gens if not any(g in data[c] for c in circuits)]
    if none:
        axes[0].text(0.02, 0.04, f"no circuit runs at generation{'s' if len(none) > 1 else ''} "
                     + ", ".join(map(str, none)), transform=axes[0].transAxes, fontsize=8.5, color=INK2)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(labels), frameon=False, fontsize=8.5,
               handlelength=2.2, columnspacing=1.4)
    fig.suptitle(f"{run.name}: circuits by hardware generation", x=0.01, ha="left", fontsize=12, color=INK)
    fig.tight_layout(rect=(0, 0.07, 1, 0.94))
    out = run / "summary" / "generations.png"
    fig.savefig(out, dpi=160, facecolor=SURFACE)
    print(f"written: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
