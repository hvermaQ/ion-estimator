"""Decoder timing model (decision 18, docs/decoder.md).

    t_decode(N)  = α_dec · N^β_dec                 per round of syndrome data, N graph nodes
    t_reaction   = t_comm + t_compute + window · t_decode(N)

For the T gadget, the decoder reads the data patch and the magic patch together (correlated
decoding, N ≈ 2·d²) over a window of k rounds. Throughput: decoding one patch's round (N ≈ d²)
must not take longer than the time between that patch's rounds (t_sweep); otherwise the backlog
grows without bound.
"""

from __future__ import annotations

from dataclasses import dataclass

from .hardware import HardwareModel


@dataclass(frozen=True)
class DecoderModel:
    alpha: float
    beta: float
    t_comm: float
    t_compute: float
    t_detect: float = 0.0          # leakage detection latency before decoding (v1.7, decision 72)

    @classmethod
    def from_hardware(cls, hw: HardwareModel) -> "DecoderModel":
        return cls(hw.alpha_dec, hw.beta_dec, hw.t_comm, hw.t_compute, getattr(hw, "t_leak_detect", 0.0))

    def t_decode(self, n_nodes: float) -> float:
        return self.alpha * n_nodes ** self.beta

    def t_reaction(self, d: int, window: int, n_patches: int = 2) -> float:
        return self.t_comm + self.t_compute + window * self.t_decode(n_patches * d * d) + self.t_detect

    def throughput_ok(self, d: int, t_between_rounds: float) -> bool:
        return self.t_decode(d * d) <= t_between_rounds
