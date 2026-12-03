"""The noise model: a hardware generation turned into one error per operation (decision 68b).

    two-qubit gate      two-qubit depolarizing error            p_2q
    single-qubit gate   single-qubit depolarizing error         p_1q
    measurement         result flipped                          c_meas · p_2q   (c_meas = 1)
    reset               wrong state prepared                    c_reset · p_2q  (c_reset = 1)
    waiting a time t    Z error                                 t / T2  ⊕  sin²(π f t)   (f = 0 by default)

`T2` follows the estimator's definition: time divided by memory error, so the Z-error probability of
a wait is `t / T2` (not `t / 2T2`). Transport and cooling add waiting time only.

`scale` multiplies every error probability by a common factor (decision 68c): fits are made at scales
where logical errors can be sampled and read back at scale 1.

Erasure (v1.7, decision 72): with `p_erase` > 0 each qubit of a two-qubit gate, and each data qubit once
per round, is erased with that probability: a herald is recorded and the qubit is left in a uniformly
random Pauli error (Stim's HERALDED_ERASE). Off by default.

The quadratic term (decision 70b, the Quantinuum emulator's form, twirled per chunk of time) is off
unless `quad_freq` is set: `f` is a frequency offset in Hz, and the two terms compose as independent
flips, `a ⊕ b = a + b − 2ab`. Scaled by `s`, it becomes `sin²(π √s f t)`, which is `s` times the
unscaled probability while the angle is small.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from ion_estimator.config import load_hardware
from ion_estimator.hardware import HardwareModel

HARDWARE_DIR = Path(__file__).resolve().parents[1] / "configs/hardware"


@dataclass(frozen=True)
class Noise:
    label: str
    p_1q: float
    p_2q: float
    p_meas: float
    p_reset: float
    idle_rate: float        # Z-error probability per second of waiting (scale / T2)
    t_1q: float             # times in seconds, unscaled
    t_layer: float          # one two-qubit layer: gate plus repositioning
    t_cool: float
    t_measure: float
    t_reset: float
    quad_freq: float = 0.0  # Hz, already scaled (√scale · f); 0: no quadratic idle term
    p_erase: float = 0.0    # v1.7 (decision 72): heralded erasure per qubit after each two-qubit gate and
                            # once per round on the data qubits; 0: none

    def idle(self, t: float) -> float:
        """Z-error probability of a qubit that waits a time t."""
        lin = min(0.5, self.idle_rate * t)
        if not self.quad_freq:
            return lin
        quad = math.sin(math.pi * self.quad_freq * t) ** 2
        return lin + quad - 2 * lin * quad

    @property
    def t_visit_fixed(self) -> float:
        """Time of a visit outside its two-qubit layers: cooling, the two basis changes, readout, reset."""
        return self.t_cool + 2 * self.t_1q + self.t_measure + self.t_reset


def from_hardware(hw: HardwareModel, scale: float = 1.0, c_meas: float = 1.0, c_reset: float = 1.0) -> Noise:
    if scale <= 0:
        raise ValueError("scale must be positive")
    n = Noise(label=f"{hw.name} x{scale:g}", p_1q=scale * hw.p_1q, p_2q=scale * hw.p_2q,
              p_meas=scale * c_meas * hw.p_2q, p_reset=scale * c_reset * hw.p_2q,
              idle_rate=scale / hw.T2, t_1q=hw.t_1q, t_layer=hw.t_layer, t_cool=hw.t_cool,
              t_measure=hw.t_measure, t_reset=hw.t_reset, p_erase=scale * getattr(hw, "p_erase", 0.0))
    if max(n.p_1q, n.p_2q, n.p_meas, n.p_reset) > 0.1:
        raise ValueError(f"scale {scale:g} gives an error probability above 0.1 for {hw.name}")
    return n


def generation(n: int, scale: float = 1.0, **kw) -> Noise:
    """The noise of hardware generation n (configs/hardware/gen<n>.yaml)."""
    return from_hardware(hardware(n), scale, **kw)


def hardware(n: int) -> HardwareModel:
    return HardwareModel.from_config(load_hardware(HARDWARE_DIR / f"gen{n}.yaml"))


def uniform(p: float) -> Noise:
    """Uniform circuit noise: every gate, measurement and reset fails with probability p; no idle error.
    The convention behind the borrowed values A = 0.03, p_th = 0.01 (set-up phase)."""
    return Noise(label=f"uniform p={p:g}", p_1q=p, p_2q=p, p_meas=p, p_reset=p, idle_rate=0.0,
                 t_1q=0.0, t_layer=0.0, t_cool=0.0, t_measure=0.0, t_reset=0.0)
