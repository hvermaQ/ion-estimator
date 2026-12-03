"""Rotation synthesis: how many T gates an arbitrary-angle Rz costs.

Two swappable models (decision 7):
  - Ross–Selinger:  3·log2(1/ε)              with ε the error allowed per rotation
  - Beverland et al.: 0.53·log2(N_R/ε_syn) + 5.3   with ε_syn the total synthesis budget

The scheduler needs a gate sequence, not just a count, so a rotation becomes a proxy sequence
T H T H … T (n_T T gates). That has the right T count and the alternating T/H structure of
synthesised sequences, which is what makes every T in it wait for the decoder (the H after each T
does not commute with the pending S). Its unitary is meaningless; never equivalence-check it.
"""

from __future__ import annotations

import math

EXACT_TOL = 1e-9


def t_per_rotation(model: str, eps_syn_total: float, n_rotations: int) -> int:
    if n_rotations <= 0:
        return 0
    if eps_syn_total <= 0:
        raise ValueError("synthesis budget must be positive")
    if model == "ross_selinger":
        eps_per = eps_syn_total / n_rotations
        return max(1, math.ceil(3.0 * math.log2(1.0 / eps_per)))
    if model == "beverland":
        return max(1, math.ceil(0.53 * math.log2(n_rotations / eps_syn_total) + 5.3))
    raise ValueError(f"unknown rotation synthesis model {model!r}")


def exact_eighths(theta: float) -> int | None:
    """If θ is a multiple of π/4, return that multiple mod 8 (Rz(kπ/4) = T^k up to phase)."""
    k = theta / (math.pi / 4)
    if abs(k - round(k)) < EXACT_TOL:
        return int(round(k)) % 8
    return None


def proxy_sequence(n_t: int) -> list[str]:
    """T H T H … T: n_t T gates separated by H."""
    seq: list[str] = []
    for i in range(n_t):
        seq.append("t")
        if i < n_t - 1:
            seq.append("h")
    return seq
