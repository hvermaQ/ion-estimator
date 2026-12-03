"""How often an idle patch gets a round: the tuned-interval case of the schedulers (design decisions 70-71).

With ``round_interval: every_sweep`` (the default) every live patch gets a round in every sweep, as
before. With ``tuned`` an idle patch may skip sweeps:

- *Which patches* (71b): idle data patches, or also stored T and Y states
  (``round_interval_patches: data_and_stock``). Factory and Y-preparation patches never skip; nor does
  a data patch in a decoder window or with a correction open, one whose next operation is ready and
  only waits for zone room, or one about to move to another tile.
- *Clock rule* (71c): at the start of a sweep an idle patch skips while ``g < τ*``, ``g`` the time since
  its last round ended; once ``g ≥ τ*`` it gets a round. ``τ*`` shorter than a sweep gives every sweep.
- *Refresh* (71d): with ``round_interval_refresh: true`` (default) a gate on a data patch that skipped
  the last sweep waits one sweep while the patch gets a round; ``false`` lets it go at once (its gap is
  charged on the round in the gate's visit). A stored state has no refresh: its gap is charged on its
  consumption round.
- *Charge* (71e, 71i, 71j): skipped sweeps cost nothing; the next round pays for the whole gap. With
  assumed values (no table) the existing ``p_eff = p_2q + g/T2``, and ``τ*`` from the same formula
  (71a). With simulated values (``run_estimate.py --fits``, table ``configs/fits/interval_<hw>.yaml``)
  ``p_L(p_2q) · ratio(g)``: the ratio interpolated linearly between the simulated waits, never below 1,
  and past the longest simulated wait the ratio there (such rounds are counted).

The estimator only reads the table; ``sims/write_interval_table.py`` writes it from experiment 11.
"""

from __future__ import annotations

import bisect
import math
from dataclasses import dataclass, field
from pathlib import Path

import yaml

from .config import ConfigError

ROUND_INTERVALS = ("every_sweep", "tuned")
INTERVAL_PATCHES = ("data", "data_and_stock")


@dataclass(frozen=True)
class IntervalCurve:
    """One distance of the table: ``τ*`` (None: no worthwhile wait, so every sweep) and the simulated
    ratio of a round after a wait to a back-to-back round."""
    tau_star: float | None
    waits: tuple[float, ...]
    ratios: tuple[float, ...]

    def ratio(self, g: float) -> tuple[float, bool]:
        """(ratio after a gap ``g``, whether ``g`` lies past the longest simulated wait)."""
        w, r = self.waits, self.ratios
        if g <= w[0]:
            return max(1.0, r[0]), False
        if g >= w[-1]:
            return max(1.0, r[-1]), g > w[-1]
        i = bisect.bisect_right(w, g)
        x0, x1, y0, y1 = w[i - 1], w[i], r[i - 1], r[i]
        return max(1.0, y0 + (y1 - y0) * (g - x0) / (x1 - x0)), False


@dataclass(frozen=True)
class IntervalTable:
    hardware: str
    path: str
    curves: dict = field(default_factory=dict)       # d -> IntervalCurve

    def describe(self) -> str:
        return f"{Path(self.path).name} (d = {', '.join(str(d) for d in sorted(self.curves))})"


def table_path(fits_dir: str | Path, hardware: str) -> Path:
    return Path(fits_dir) / f"interval_{hardware}.yaml"


def load_interval_table(fits_dir: str | Path, hardware: str) -> IntervalTable:
    """The interval table of one hardware file. Raises if it is missing or not usable (71a: a simulated
    + tuned run never falls back to assumed values)."""
    path = table_path(fits_dir, hardware)
    if not path.exists():
        raise ConfigError(f"round_interval tuned with fitted values needs {path} (written by "
                          f"sims/write_interval_table.py from experiment 11), or run without fits")
    data = yaml.safe_load(path.read_text()) or {}
    curves = {}
    for d, e in (data.get("distances") or {}).items():
        waits = tuple(float(x) for x in e.get("waits") or ())
        ratios = tuple(float(x) for x in e.get("ratio") or ())
        if len(waits) < 2 or len(waits) != len(ratios) or waits[0] != 0.0 \
                or any(b <= a for a, b in zip(waits, waits[1:])) or not all(x > 0 and math.isfinite(x) for x in ratios):
            raise ConfigError(f"{path}: d = {d}: waits must start at 0 and increase, one positive ratio per wait")
        ts = e.get("tau_star")
        if ts is not None and not (isinstance(ts, (int, float)) and ts > 0):
            raise ConfigError(f"{path}: d = {d}: tau_star must be positive or null ({ts!r})")
        curves[int(d)] = IntervalCurve(float(ts) if ts is not None else None, waits, ratios)
    if not curves:
        raise ConfigError(f"{path}: no distances")
    return IntervalTable(hardware, str(path), curves)


def check_distances(table: IntervalTable, ds) -> None:
    """71h: a simulated + tuned run with a scanned distance missing from the table refuses to run."""
    missing = sorted(set(int(d) for d in ds) - set(table.curves))
    if missing:
        raise ConfigError(f"{table.path} has no entry for d = {', '.join(map(str, missing))} (scanned); "
                          f"extend experiment 11 (sims/run_interval_large.sh) or narrow scan.d")


def assumed_tau_star(T2: float, p_2q: float, d: int, t_round: float) -> float | None:
    """71a: ``τ*`` minimising ``(p_2q + τ/T2)^k / (t + τ)``, ``k = (d+1)/2``, ``t`` a round in the zone
    (``hw.gate_time()``): ``τ* = (T2·p_2q − k·t)/(k − 1)``; None (every sweep) when not positive."""
    k = (d + 1) / 2
    tau = (T2 * p_2q - k * t_round) / (k - 1)
    return tau if tau > 0 else None


class RoundInterval:
    """The tuned-interval settings of one schedule (one distance) and its counters (71k)."""

    def __init__(self, model, hw, d: int) -> None:
        self.on = model.round_interval == "tuned"
        self.stock = self.on and model.round_interval_patches == "data_and_stock"
        self.refresh = self.on and model.round_interval_refresh
        table = getattr(model, "interval_table", None) if self.on else None
        self.simulated = table is not None
        self.curve = None
        if self.simulated:
            if d not in table.curves:
                raise ConfigError(f"{table.path} has no entry for d = {d}")
            self.curve = table.curves[d]
            tau = self.curve.tau_star
        elif self.on:
            tau = assumed_tau_star(hw.T2, hw.p_2q, d, hw.gate_time())
        else:
            tau = None
        self.tau = tau or 0.0                    # 0: never skips
        self.source = table.describe() if self.simulated else ("formula (assumed values)" if self.on else "")
        self.rounds_skipped = 0
        self.visits_saved = 0
        self.refresh_waits = 0
        self.past_table = 0

    def skips(self, g: float) -> bool:
        # τ* = 0 never skips: a sweep's summed durations can put a round's end a rounding error past the
        # next sweep's start, which would make g slightly negative
        return self.tau > 0 and g < self.tau

    def due_before_next(self, gaps: list[float]) -> bool:
        """Would any patch that just got a round skip the next sweep? (No fast-forward then, 71g.)"""
        return self.tau > 0 and any(g < self.tau for g in gaps)

    def ratio(self, g: float) -> float:
        r, past = self.curve.ratio(g)
        if past:
            self.past_table += 1
        return r

    def repeats_while_skipping(self, gaps_at_next: list[float], t_sweep: float) -> int:
        """How many repeated sweeps (fast-forward, 71g) keep every currently skipping patch skipping:
        a patch whose gap at the next sweep's start is ``g`` skips at the start of repeat j (j = 1, 2, ...)
        while ``g + (j − 1)·t_sweep < τ*``."""
        n = math.inf
        for g in gaps_at_next:
            if g >= self.tau:
                return 0
            n = min(n, math.ceil((self.tau - g) / t_sweep) if t_sweep > 0 else 0)
        return n

    def summary(self, rounds_data: int, extra: dict | None = None) -> dict:
        if not self.on:
            return {}
        out = {"mode": "tuned", "values": "simulated" if self.simulated else "assumed", "source": self.source,
               "tau_star": self.tau or None, "patches": "data_and_stock" if self.stock else "data",
               "refresh": self.refresh, "rounds_data": rounds_data, "rounds_skipped": self.rounds_skipped,
               "visits_saved": self.visits_saved, "refresh_waits": self.refresh_waits,
               "rounds_past_table": self.past_table}
        if extra:
            out.update(extra)
        return out
