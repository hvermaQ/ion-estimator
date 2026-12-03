"""Shared plotting style and helpers for the analysis notebooks.

Colours are the reference data-viz palette, used unchanged and in its documented order (validated
there for colour-vision deficiency on adjacent pairs; the first three slots also on all pairs, so
scatter plots use at most three colours). Every figure is followed by a table view in the notebook,
so no value depends on colour alone.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

FIG_DIR = ROOT / "figures"

# Categorical slots, light mode, fixed order (never cycled past 8).
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"

# Fixed colour per entity, so a colour always means the same thing across figures.
CAUSE_COLOR = {"zone": SLOTS[0], "factory": SLOTS[1], "reaction": SLOTS[2]}
ERROR_COLOR = {"P_mem": SLOTS[0], "P_T": SLOTS[1], "P_Y": SLOTS[2], "P_syn": SLOTS[3]}
D_COLOR = {3: SLOTS[0], 5: SLOTS[1], 7: SLOTS[2]}


def apply_style() -> None:
    mpl.rcParams.update({
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Arial", "DejaVu Sans"],
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": INK_2,
        "axes.titlecolor": INK,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.edgecolor": AXIS,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "grid.linestyle": "-",
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.labelcolor": INK_2,
        "ytick.labelcolor": INK_2,
        "lines.linewidth": 2.0,
        "lines.markersize": 7,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "figure.dpi": 110,
    })


def save(fig, name: str, subdir: str) -> Path:
    """Save a figure as PNG (and SVG) under figures/<subdir>/."""
    out = FIG_DIR / subdir
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"{name}.png"
    fig.savefig(path, dpi=200, bbox_inches="tight")
    fig.savefig(out / f"{name}.svg", bbox_inches="tight")
    return path


def fmt_time(t: float) -> str:
    if t >= 1:
        return f"{t:.3g} s"
    if t >= 1e-3:
        return f"{t * 1e3:.3g} ms"
    return f"{t * 1e6:.3g} µs"


def table(rows: list[dict], cols: list[str] | None = None, floatfmt: str = ".3g"):
    """Markdown table view of a figure's data (the accessible twin of every chart)."""
    from IPython.display import Markdown

    if not rows:
        return Markdown("_(no rows)_")
    cols = cols or list(rows[0])

    def cell(v):
        if isinstance(v, float):
            return format(v, floatfmt)
        return str(v)

    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(cell(r.get(c, "")) for c in cols) + " |" for r in rows]
    return Markdown("\n".join(lines))


def stacked_hbar(ax, labels: list[str], parts: dict[str, list[float]], colors: dict[str, str],
                 value_fmt=None, min_label_frac: float = 0.12) -> None:
    """Horizontal stacked bars with a 2 px surface gap between segments and selective in-segment
    labels (only where the segment is wide enough)."""
    left = [0.0] * len(labels)
    totals = [sum(parts[k][i] for k in parts) for i in range(len(labels))]
    for key, vals in parts.items():
        ax.barh(labels, vals, left=left, color=colors[key], label=key, height=0.55,
                edgecolor=SURFACE, linewidth=2)
        for i, v in enumerate(vals):
            if totals[i] and v / totals[i] >= min_label_frac and value_fmt:
                # white text on fills, dark ink on the yellow slot (reference palette rule)
                ax.text(left[i] + v / 2, i, value_fmt(v), ha="center", va="center",
                        color=INK if colors[key] == SLOTS[3] else "#ffffff", fontsize=8)
        left = [l + v for l, v in zip(left, vals)]
    ax.invert_yaxis()
    ax.grid(axis="y", visible=False)
