"""Unit handling. Every time is stored in seconds internally (mixing µs and ms is the first bug to
expect), so config values are converted here, once, on load."""

from __future__ import annotations

_TIME_SCALE = {
    "s": 1.0,
    "ms": 1e-3,
    "us": 1e-6,
    "µs": 1e-6,
    "ns": 1e-9,
}

_DIMENSIONLESS = {"", "ions", "patches", "rounds", None}

_RATE_SCALE = {"1/s": 1.0, "/s": 1.0, "1/min": 1 / 60, "1/h": 1 / 3600}   # rates in 1/s (decision 72)


def is_rate_unit(unit: str | None) -> bool:
    return unit in _RATE_SCALE


def to_per_second(value: float, unit: str) -> float:
    return float(value) * _RATE_SCALE[unit]


def to_seconds(value: float, unit: str) -> float:
    """Convert a time value to seconds."""
    if unit not in _TIME_SCALE:
        raise ValueError(f"unknown time unit {unit!r}; expected one of {sorted(_TIME_SCALE)}")
    return float(value) * _TIME_SCALE[unit]


def is_time_unit(unit: str | None) -> bool:
    return unit in _TIME_SCALE


def is_dimensionless(unit: str | None) -> bool:
    return unit in _DIMENSIONLESS
