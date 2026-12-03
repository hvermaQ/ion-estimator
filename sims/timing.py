"""Decode time (experiment 10): seconds a decoder needs per round of checks, against the problem size.

Sampling time is excluded: shots are drawn first, then only the decoder is timed, on one core. The
estimator's model is  t_decode = α·N^β  per round, N = d² per patch decoded together (decoder.py).
What transfers from here to a real decoder is the growth with N (β) and the dependence on the error
rate; the absolute speed (α) is that of this software on this machine.
"""

from __future__ import annotations

import math
import time

import numpy as np
import sinter
import stim

from .sample import custom_decoders


def decoder(name: str) -> sinter.Decoder:
    return custom_decoders()[name] if name != "pymatching" else sinter.BUILT_IN_DECODERS["pymatching"]


def decode_seconds(circuit: stim.Circuit, name: str, shots: int = 20_000, whole_faults: bool = False,
                   seed: int = 11, repeats: int = 3) -> float:
    """Seconds per shot spent decoding (best of `repeats`), sampling and set-up excluded."""
    dem = circuit.detector_error_model() if whole_faults else circuit.detector_error_model(decompose_errors=True)
    compiled = decoder(name).compile_decoder_for_dem(dem=dem)
    det = circuit.compile_detector_sampler(seed=seed).sample(shots, bit_packed=True)
    best = math.inf
    for _ in range(repeats):
        t = time.perf_counter()
        compiled.decode_shots_bit_packed(bit_packed_detection_event_data=det)
        best = min(best, time.perf_counter() - t)
    return best / shots


def fit_scaling(points) -> tuple[float, float]:
    """(α, β) of  t = α·N^β  through (N, seconds) points, by a straight line in logarithms."""
    pts = [(n, t) for n, t in points if n > 0 and t > 0]
    if len(pts) < 2:
        raise ValueError("need at least two sizes")
    x, y = np.log([n for n, _ in pts]), np.log([t for _, t in pts])
    beta, ln_alpha = np.polyfit(x, y, 1)
    return float(math.exp(ln_alpha)), float(beta)
