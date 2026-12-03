"""Hardware timing model: layer, round, transport and visit times.

Timing hierarchy (docs/architecture.md):

    t_layer = t_2q + t_reposition                       one two-qubit layer
    round   = 2·t_1q + 4·t_layer                        basis change, 4 CNOT layers, basis change
    t_visit = t_load(d, N) + t_cool + layers + t_measure + t_reset
    t_sweep = sum of the visit times in one sweep

``t_load``, ``t_cool``, ``t_measure`` and ``t_reset`` are paid once per visit whatever the visit
contains; gates only add layers.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from .config import HardwareConfig
from .qec import ions_per_patch


@dataclass(frozen=True)
class HardwareModel:
    """Plain-float view of a hardware config, with the timing formulas."""

    name: str
    N_max: float
    S: float
    t_max: float | None
    p_1q: float
    p_2q: float
    t_1q: float
    t_2q: float
    t_reposition: float
    t_measure: float
    t_reset: float
    t_hop: float
    t_split: float
    t_merge: float
    t_junction_in: float
    t_junction_out: float
    junctions_per_trip: float
    t_cool: float
    crystal_ions: int | None       # ions moved together through a junction; None = whole patch
    G: int | str                   # tiles (zones) on the chip; "max" = enough for one visit per tile
    T2: float
    alpha_dec: float
    beta_dec: float
    t_comm: float
    t_compute: float
    A: float
    p_th: float
    # v1.7 (decision 72, erasure.py): all zero unless the file's `loss` section sets them
    p_erase: float = 0.0           # erasure (heralded) probability per qubit per two-qubit gate and per round
    loss_rate: float = 0.0         # ion loss per ion per second (1/s)
    t_reload: float = 0.0          # time to replace a lost ion from a reservoir
    t_leak_detect: float = 0.0     # leakage detection latency, added to the reaction time

    @classmethod
    def from_config(cls, cfg: HardwareConfig) -> "HardwareModel":
        v = cfg.values
        return cls(
            name=cfg.name,
            N_max=v["N_max"], S=v["S"], t_max=v.get("t_max"),
            p_1q=v["p_1q"], p_2q=v["p_2q"],
            t_1q=v["t_1q"], t_2q=v["t_2q"], t_reposition=v["t_reposition"],
            t_measure=v["t_measure"], t_reset=v["t_reset"],
            t_hop=v["t_hop"], t_split=v["t_split"], t_merge=v["t_merge"],
            t_junction_in=v["t_junction_in"], t_junction_out=v["t_junction_out"],
            junctions_per_trip=v.get("junctions_per_trip", 1.0),
            t_cool=v["t_cool"], crystal_ions=cfg.crystal_ions, G=cfg.G,
            T2=v["T2"],
            alpha_dec=v["alpha_dec"], beta_dec=v["beta_dec"],
            t_comm=v["t_comm"], t_compute=v["t_compute"],
            A=v["A"], p_th=v["p_th"],
            p_erase=v.get("p_erase", 0.0), loss_rate=v.get("loss_rate", 0.0),
            t_reload=v.get("t_reload", 0.0), t_leak_detect=v.get("t_leak_detect", 0.0),
        )

    # ---- layers and rounds -------------------------------------------------------------

    @property
    def t_layer(self) -> float:
        """One two-qubit layer. Gates in a layer run together, but partners change between layers
        (each ancilla meets a different data qubit), so ions are moved into new pairs once per layer."""
        return self.t_2q + self.t_reposition

    def round_layers_time(self, extra_2q_layers: int = 0, extra_1q_layers: int = 0) -> float:
        """Gate time of one QEC round plus any logical-gate layers riding in the same visit.

        A round is 4 CNOT layers plus a basis-change layer on the X-check ancillas before and after
        (t_init + 2·t_1q + 4·t_2q + t_meas). A transversal CNOT adds one two-qubit layer; an H
        or an X-basis readout adds one single-qubit layer.
        """
        return (2 + extra_1q_layers) * self.t_1q + (4 + extra_2q_layers) * self.t_layer

    # ---- transport -------------------------------------------------------------------

    def t_load(self, d: int, n_live_patches: int) -> float:
        """Moving a visit's patches from the shelf into the zone and back (decision 16).

        One-way trip = hop term + per-trip primitives:
          hop term: t_hop · d · √N, the worst-case trip for a patch of linear size ~d to the centre
                    of a layout of N patches.
          per trip: split + merge + junctions·(entry + exit).
        Patches in a visit move in parallel. The per-trip primitives are paid once per crystal the
        patch moves as (``crystals``): once for the whole patch, or per ion with ``crystal_ions = 1``
        (the old ``per_ion``). This flat formula does not pipeline crystals; the routed model (v1.2,
        ``route_model = routed``) does. The load time is the round trip (in and out).
        """
        hops = self.t_hop * d * math.sqrt(max(n_live_patches, 1))
        per_trip = self.t_split + self.t_merge + self.junctions_per_trip * (
            self.t_junction_in + self.t_junction_out)
        per_trip *= self.crystals(d)
        return 2.0 * (hops + per_trip)

    def crystals(self, d: int) -> int:
        """Crystals a patch of distance d moves as through a junction (decision 31)."""
        if self.crystal_ions is None:
            return 1
        return math.ceil(ions_per_patch(d) / self.crystal_ions)

    # ---- visits ------------------------------------------------------------------------

    def visit_time(self, d: int, n_live_patches: int, extra_2q_layers: int = 0,
                   extra_1q_layers: int = 0, helper_readout: bool = False) -> float:
        """Time of one visit.

        ``helper_readout``: a gadget's helper patch (magic or Y state) gets the buffer round and is
        then read out, so the visit pays one more ``t_measure`` (decision 11).
        """
        return (self.t_load(d, n_live_patches)
                + self.t_cool
                + self.round_layers_time(extra_2q_layers, extra_1q_layers)
                + self.t_measure * (2 if helper_readout else 1)
                + self.t_reset)

    def gate_time(self, extra_2q_layers: int = 0, extra_1q_layers: int = 0,
                  helper_readout: bool = False) -> float:
        """A visit without its transport: cool, the round's layers (plus any gate layers), readout and
        reset. The tiled scheduler's gate period (decision 32)."""
        return (self.t_cool + self.round_layers_time(extra_2q_layers, extra_1q_layers)
                + self.t_measure * (2 if helper_readout else 1) + self.t_reset)

    def min_visit_time(self, d: int) -> float:
        """Shortest possible visit (one patch on the machine, plain round). Used for lower bounds."""
        return self.visit_time(d, 1)

    def patches_per_zone(self, d: int) -> int:
        return int(self.S // ions_per_patch(d))
