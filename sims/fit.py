"""Fits of the logical error formula, with error bars.

    p_L(p, d) = A · (p / p_th)^((d+1)/2)        per patch per round

A run of r rounds fails with probability P; the error per round is  (1 − (1 − 2P)^(1/r)) / 2,  which
undoes the cancelling of two flips. Taking logarithms the formula is linear in (ln A, ln p_th):

    ln p_L − k·ln p = ln A − k·ln p_th,      k = (d+1)/2

so the fit is a weighted least-squares line through the points, weights from the counting error.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


def per_round(P: float, rounds: int) -> float:
    """Error per round from the failure probability P of `rounds` rounds."""
    if not 0 <= P < 0.5:
        raise ValueError("failure probability must lie in [0, 0.5)")
    return 0.5 * (1.0 - (1.0 - 2.0 * P) ** (1.0 / rounds))


def rate(errors: int, shots: int, rounds: int) -> tuple[float, float]:
    """(error per round, its standard error) from counts. The standard error is the binomial one,
    carried through `per_round`."""
    P = errors / shots
    sigma_P = math.sqrt(max(P * (1 - P), 1.0 / shots ** 2) / shots)
    p = per_round(P, rounds)
    return p, sigma_P * (1.0 - 2.0 * P) ** (1.0 / rounds - 1.0) / rounds


@dataclass(frozen=True)
class PowerLawFit:
    A: float
    p_th: float
    A_err: float            # one standard deviation
    p_th_err: float
    chi2: float
    dof: int
    n_points: int

    def p_logical(self, p: float, d: int) -> float:
        return self.A * (p / self.p_th) ** ((d + 1) / 2)

    def as_dict(self) -> dict:
        return {k: (float(v) if isinstance(v, float) else v) for k, v in self.__dict__.items()}


def fit_power_law(points) -> PowerLawFit:
    """`points`: iterable of (p, d, p_L, sigma_p_L), with p_L > 0. Needs at least two distances or
    two values of p (otherwise A and p_th cannot be told apart)."""
    pts = [(p, d, y, s) for p, d, y, s in points if y > 0 and s > 0]
    if len(pts) < 2:
        raise ValueError("need at least two points with errors seen")
    k = np.array([(d + 1) / 2 for _, d, _, _ in pts])
    lp = np.log([p for p, _, _, _ in pts])
    y = np.log([y for _, _, y, _ in pts]) - k * lp
    w = np.array([y_ / s for _, _, y_, s in pts])          # 1 / sigma of ln p_L
    X = np.column_stack([np.ones_like(k), -k])               # unknowns: ln A, ln p_th
    if np.linalg.matrix_rank(X) < 2:
        raise ValueError("all points share one distance: A and p_th cannot be separated")
    Xw, yw = X * w[:, None], y * w
    cov = np.linalg.inv(Xw.T @ Xw)
    beta = cov @ Xw.T @ yw
    chi2 = float(np.sum((yw - Xw @ beta) ** 2))
    dof = len(pts) - 2
    if dof > 0 and chi2 / dof > 1:                           # scatter beyond counting error: widen the bars
        cov = cov * chi2 / dof
    A, p_th = math.exp(beta[0]), math.exp(beta[1])
    return PowerLawFit(A=A, p_th=p_th, A_err=A * math.sqrt(cov[0, 0]), p_th_err=p_th * math.sqrt(cov[1, 1]),
                       chi2=chi2, dof=dof, n_points=len(pts))


def fit_threshold(points, A: float) -> tuple[float, float]:
    """(p_th, its standard error) of the same formula with A held fixed: each point gives
    ln p_th = ln p − (ln p_L − ln A)/k, and the points are averaged with their counting weights."""
    pts = [(p, d, y, s) for p, d, y, s in points if y > 0 and s > 0]
    if not pts:
        raise ValueError("need at least one point with errors seen")
    k = np.array([(d + 1) / 2 for _, d, _, _ in pts])
    est = np.log([p for p, _, _, _ in pts]) - (np.log([y for _, _, y, _ in pts]) - math.log(A)) / k
    w = (k * np.array([y / s for _, _, y, s in pts])) ** 2
    mean = float(np.sum(w * est) / np.sum(w))
    var = 1.0 / float(np.sum(w))
    if len(pts) > 1:
        chi2 = float(np.sum(w * (est - mean) ** 2))
        var *= max(1.0, chi2 / (len(pts) - 1))
    return math.exp(mean), math.exp(mean) * math.sqrt(var)
