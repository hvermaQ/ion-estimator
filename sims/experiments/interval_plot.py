#!/usr/bin/env python3
"""Plots of experiment 11 (decision 70f), from one fit file of sims/experiments/interval.py.

Figure 1, the map: per distance, x = linear idle rate gamma (1/s), y = frequency offset f (Hz), both
physical and unscaled; colour = tau* of the fitted law (ms); white line = where waiting gains 5%
(gain R(0)/R(tau*) = 1.05); circles = simulated curves, coloured by their simulated tau*; dashed line =
the generation's own linear rate 1/T2. Curves with gamma = 0 or f = 0 sit on the bottom and left edges.
Hatched: where the quadratic term passes its first maximum before the law's optimum (outside the model).

Figure 2, the curves: R(tau) of every simulated curve per distance, with the fitted law over it.

    .venv-sims/bin/python -m sims.experiments.interval_plot configs/fits/interval_gen3_<time>.yaml
(run from ion-estimator/). Writes to figures/interval/<fit file name>/, a new folder.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

from . import interval as iv  # noqa: E402
from .memory import ROOT  # noqa: E402

FIGURES = ROOT / "figures/interval"


def law_maps(fit: dict, d: int, gammas, freqs):
    """(tau* in s, gain, interior) of the law over the (gamma, f) grid."""
    gen = int(fit["noise"].removeprefix("gen"))
    nz0, s = iv.scaled_noise(gen, fit["p_sim"], 0.0, 0.0)
    e = fit["distances"][d]
    T = np.full((len(freqs), len(gammas)), np.nan)
    G, I = np.full_like(T, np.nan), np.zeros_like(T, dtype=bool)
    for i, f in enumerate(freqs):
        for j, g in enumerate(gammas):
            T[i, j], G[i, j], I[i, j] = iv.law_optimum(g, f, nz0, s, e["law"], e["p_Z"]["value"])
    return T, G, I


def figure_map(fit: dict, out: Path) -> Path:
    ds = [d for d in fit["distances"] if "law" in fit["distances"][d]]
    sim = [c for d in ds for c in fit["distances"][d]["curves"]]
    gpos = [c["gamma"] for c in sim if c["gamma"]] or [1.0 / fit["T2"]]
    fpos = [c["f"] for c in sim if c["f"]] or [0.1]
    g_lo, g_hi = min(gpos) / 10, max(gpos) * 3
    f_lo, f_hi = min(fpos) / 10, max(fpos) * 3
    gammas, freqs = np.geomspace(g_lo, g_hi, 70), np.geomspace(f_lo, f_hi, 70)
    norm = LogNorm(1e-1, 1e3)                                   # ms
    fig, axes = plt.subplots(1, len(ds), figsize=(4.6 * len(ds), 4.4), sharey=True, squeeze=False)
    for ax, d in zip(axes[0], ds):
        T, G, I = law_maps(fit, d, gammas, freqs)
        cs = ax.pcolormesh(gammas, freqs, np.where(I, T * 1e3, np.nan), norm=norm, cmap="viridis", shading="auto")
        ax.contourf(gammas, freqs, (~I).astype(float), levels=[0.5, 1.5], colors="none", hatches=["//"])
        ax.contour(gammas, freqs, G, levels=[iv.GAIN_MIN], colors="white", linewidths=2)
        for c in fit["distances"][d]["curves"]:
            x = c["gamma"] if c["gamma"] else g_lo * 1.15
            y = c["f"] if c["f"] else f_lo * 1.15
            ax.scatter([x], [y], c=[max(c["tau_star"], 1e-7) * 1e3], norm=norm, cmap="viridis",
                       edgecolors="black" if c["feasible"] else "red", s=70, zorder=3)
        ax.axvline(1 / fit["T2"], color="white", ls="--", lw=1)
        ax.set_xscale("log"), ax.set_yscale("log")
        ax.set_xlim(g_lo, g_hi), ax.set_ylim(f_lo, f_hi)
        law = fit["distances"][d]["law"]
        ax.set_title(f"d = {d}   g = {law['implied_g']:.2f},  χ²/dof = {law['chi2_dof']:.1f}", loc="left", fontsize=9)
        ax.set_xlabel(r"linear idle rate $\gamma$ (1/s)")
    axes[0][0].set_ylabel(r"frequency offset $f$ (Hz)")
    fig.colorbar(cs, ax=axes[0].tolist(), label=r"$\tau^*$ (ms), fitted law")
    fig.suptitle(f"{fit['noise']}: best wait between rounds. White: gain 5%. Circles: simulated "
                 f"(red edge: not feasible). Dashed: 1/T2. Visit {fit['t_visit'] * 1e3:.2f} ms",
                 x=0.01, ha="left", fontsize=10)
    path = out / "interval_map.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def figure_curves(fit: dict, out: Path) -> Path:
    gen = int(fit["noise"].removeprefix("gen"))
    nz0, s = iv.scaled_noise(gen, fit["p_sim"], 0.0, 0.0)
    ds = list(fit["distances"])
    fig, axes = plt.subplots(1, len(ds), figsize=(4.6 * len(ds), 4.2), squeeze=False)
    for ax, d in zip(axes[0], ds):
        e = fit["distances"][d]
        for k, c in enumerate(e["curves"]):
            col = plt.cm.tab20(k % 20)
            per = np.array([q["tau"] for q in c["points"]]) + fit["t_visit"]
            ax.errorbar(per * 1e3, [q["R"] for q in c["points"]], [q["R_err"] for q in c["points"]],
                        fmt="o", ms=3, color=col, label=f"γ={c['gamma']:.2g}, f={c['f']:g}")
            if "law" in e:
                tau = np.geomspace(1e-6, max(per), 300)
                tau = tau[iv.valid(tau, math.sqrt(s) * c["f"], nz0.t_visit_fixed)]
                ax.plot((tau + fit["t_visit"]) * 1e3,
                        iv.law_rate(tau, c["gamma"], c["f"], nz0, s, e["law"], e["p_Z"]["value"]), color=col, lw=1)
        ax.set_xscale("log"), ax.set_yscale("log")
        ax.set_xlabel("period t_visit + τ (ms)"), ax.set_title(f"d = {d}", loc="left")
    axes[0][0].set_ylabel("R: error per second (scaled rates)")
    axes[0][-1].legend(fontsize=6, ncol=2, loc="upper left", bbox_to_anchor=(1.02, 1))
    path = out / "interval_curves.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fit", type=Path)
    ap.add_argument("--out", type=Path, default=None, help="folder (default figures/interval/<fit name>/)")
    a = ap.parse_args(argv)
    fit = yaml.safe_load(a.fit.read_text())
    out = a.out or FIGURES / a.fit.stem
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f"{out} exists and is not empty; give --out")
    out.mkdir(parents=True, exist_ok=True)
    for p in (figure_map(fit, out), figure_curves(fit, out)):
        print(f"wrote {p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
