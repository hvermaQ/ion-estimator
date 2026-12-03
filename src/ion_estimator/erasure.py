"""Erasure, ion loss and leakage, v1.7 (design decision 72).

Three aspects, kept apart:

- *Error, inside the scheduler.* A heralded (erasure) error has a known location, so the code corrects
  more of them than of unknown errors, but more errors than with no loss at all. Every round's ``p_L``
  is multiplied by a factor ``F(x, d) = p_L(p_2q, p_e) / p_L(p_2q, 0)``, ``x = p_e / p_2q``:
  - simulated values (``--fits``): from ``configs/fits/erasure_<hardware>.yaml``, written by
    ``sims/experiments/erasure.py`` (memory with heralded erasures after every two-qubit gate and once per
    round on the data qubits, decoded with the heralds), interpolated linearly in ``x``; an ``x`` outside
    the table refuses to run;
  - assumed values (no table): the erasures counted as unknown errors, ``F = (1 + x)^((d+1)/2)``: an upper
    figure, since heralding can only help.
  The budget needs no new term: the loss error is inside ``P_mem``, ``P_T``, ``P_Y``. Factory output
  errors (``p_out``, ``c_inj``) are not rescaled (a limit of v1.7).
- *Leakage* is an erasure detected late: ``t_leak_detect`` is added to the reaction time (``decoder.py``).
- *Time and qubits, after scheduling.* With ``n = λ·∫N dt`` expected losses in a run (λ the loss rate per
  ion per second, ``∫N dt`` the live ions over time), the runtime lies between ``T`` (losses off the
  critical path) and ``T + n·t_reload`` (all on it, one after another); point acceptance is unchanged.
  Each tile keeps spare ions to reload from, sized so that running out has probability below
  ``RESERVOIR_TAIL`` (a Poisson tail per tile, losses spread evenly over the tiles); reported next to the
  peak qubits, not inside them. ``t_reload / t_round`` is reported: the error model assumes a reload within
  a round (decision 72, item 5).
"""

from __future__ import annotations

import bisect
import math
from dataclasses import dataclass, field
from pathlib import Path

import yaml

from .config import ConfigError

RESERVOIR_TAIL = 1e-3


@dataclass(frozen=True)
class ErasureTable:
    hardware: str
    path: str
    curves: dict = field(default_factory=dict)      # d -> (xs, factors), xs increasing from 0

    def factor(self, x: float, d: int) -> float:
        if d not in self.curves:
            raise ConfigError(f"{self.path} has no entry for d = {d}")
        xs, fs = self.curves[d]
        if x < xs[0] - 1e-12 or x > xs[-1] * (1 + 1e-9):
            raise ConfigError(f"{self.path}: p_erase / p_2q = {x:.3g} lies outside the table "
                              f"[{xs[0]:g}, {xs[-1]:g}] for d = {d}")
        i = min(max(bisect.bisect_right(xs, x), 1), len(xs) - 1)
        x0, x1, f0, f1 = xs[i - 1], xs[i], fs[i - 1], fs[i]
        return max(1.0, f0 + (f1 - f0) * (x - x0) / (x1 - x0))


def load_erasure_table(fits_dir: str | Path, hardware: str) -> ErasureTable:
    path = Path(fits_dir) / f"erasure_{hardware}.yaml"
    if not path.exists():
        raise ConfigError(f"p_erase > 0 with fitted values needs {path} (sims/experiments/erasure.py), "
                          f"or run without fits")
    data = yaml.safe_load(path.read_text()) or {}
    curves = {}
    for d, e in (data.get("distances") or {}).items():
        xs = tuple(float(x) for x in e.get("x") or ())
        fs = tuple(float(f) for f in e.get("factor") or ())
        if len(xs) < 2 or len(xs) != len(fs) or xs[0] != 0.0 or any(b <= a for a, b in zip(xs, xs[1:])) \
                or not all(f > 0 and math.isfinite(f) for f in fs):
            raise ConfigError(f"{path}: d = {d}: x must start at 0 and increase, one positive factor per x")
        curves[int(d)] = (xs, fs)
    if not curves:
        raise ConfigError(f"{path}: no distances")
    return ErasureTable(hardware, str(path), curves)


def erasure_factor(p_erase: float, p_2q: float, d: int, table: ErasureTable | None = None) -> float:
    """F(x, d) multiplying every round's p_L at distance d (1 without erasures)."""
    if p_erase <= 0:
        return 1.0
    x = p_erase / p_2q
    if table is not None:
        return table.factor(x, abs(d))
    return (1.0 + x) ** ((abs(d) + 1) / 2)


class ErasureScale:
    """Per schedule: the factor by distance (factory patches have their own distances), cached."""

    def __init__(self, hw, model) -> None:
        self.p_erase = getattr(hw, "p_erase", 0.0)
        self.p_2q = hw.p_2q
        self.A = hw.A
        self.table = getattr(model, "erasure_table", None)
        self.cache: dict[int, float] = {}

    def A_of(self, dist: int) -> float:
        """A times the factor at this distance: p_L = A·F·(p/p_th)^((d+1)/2). Exactly A without erasures."""
        if self.p_erase <= 0:
            return self.A
        v = self.cache.get(dist)
        if v is None:
            v = self.cache[dist] = self.A * erasure_factor(self.p_erase, self.p_2q, dist, self.table)
        return v


def poisson_quantile(mu: float, tail: float = RESERVOIR_TAIL) -> int:
    """The smallest k with P(Poisson(mu) > k) < tail."""
    if mu <= 0:
        return 0
    k = 0
    term = math.exp(-mu) if mu < 700 else 0.0
    if term == 0.0:                                  # large mean: normal approximation, rounded up
        z = math.sqrt(2) * _erfinv(1 - 2 * tail)
        return int(math.ceil(mu + z * math.sqrt(mu)))
    cdf = term
    while 1 - cdf >= tail:
        k += 1
        term *= mu / k
        cdf += term
    return k


def _erfinv(y: float) -> float:
    """Inverse error function (Winitzki's approximation refined by two Newton steps)."""
    a = 0.147
    ln = math.log(1 - y * y)
    s = 2 / (math.pi * a) + ln / 2
    x = math.copysign(math.sqrt(math.sqrt(s * s - ln / a) - s), y)
    for _ in range(2):
        x -= (math.erf(x) - y) / (2 / math.sqrt(math.pi) * math.exp(-x * x))
    return x


def loss_overheads(hw, runtime: float, avg_ions: float, tiles: int, t_round: float) -> dict:
    """After scheduling (decision 72, items 7-8): expected losses, the runtime bracket, the reservoir.
    {} when the hardware has no loss rate, reload time or erasures."""
    lam, t_rel = getattr(hw, "loss_rate", 0.0), getattr(hw, "t_reload", 0.0)
    if not (lam > 0 or t_rel > 0 or getattr(hw, "p_erase", 0.0) > 0 or getattr(hw, "t_leak_detect", 0.0) > 0):
        return {}
    n = lam * avg_ions * runtime
    tiles = max(1, int(tiles))
    per_tile = poisson_quantile(n / tiles)
    return {"expected_losses": n, "runtime_min": runtime, "runtime_max": runtime + n * t_rel,
            "reservoir_per_tile": per_tile, "reservoir_ions": per_tile * tiles, "reservoir_tail": RESERVOIR_TAIL,
            "t_reload_over_t_round": t_rel / t_round if t_round > 0 else None,
            "p_erase": getattr(hw, "p_erase", 0.0), "t_leak_detect": getattr(hw, "t_leak_detect", 0.0)}
