"""Helper-state supply: magic-state factories and Y-state preparation (docs/factories.md).

A factory is a list of **phases** (design decision 39). A phase is a period in which the factory does
one kind of thing with one size of patch; it records its live patches and their distance, its rounds,
whether an attempt is checked at its end, and how patch errors reach the state being made.

Two kinds of error are kept apart:
  - physical faults inside a patch become logical errors through the power law, ``p_L`` per round;
  - a state that is logically wrong passes its error 1:1 to whatever consumes it.
Every state therefore carries a running error (``Acc.e``): what its protocol leaves, plus every
patch-round ``p_L`` that reaches it. Errors are added, never drawn; only attempt outcomes are drawn
(``factory_output: random``), and with ``expected`` each attempt phase lasts its mean time.

Designs (decision 45), each built for one data distance ``d``:
  injection            inject a physical T state, grow to distance d; no distillation (decision 51)
  cultivation          try (small patch, check) -> grow into a distance-d patch
  15to1                Wan's transversal 15-to-1 (arXiv:2410.17992v3, Fig. 5): encode -> consume 15
                       input patches -> measure (conditional S as a Y-basis readout) -> check
  15to1_shrink         Wan Fig. 11: encode -> shrink and measure with a faulty physical T -> check
  hybrid               k cultivation units -> buffer -> one 15-to-1
  two_level            k lower 15-to-1 units -> buffer -> one 15-to-1
  three_level          k two-level units (each fed by its own k_lower 15-to-1 units) -> buffer -> one 15-to-1
  Y state              one patch, floor(d/2)+2 rounds (Gidney, in-place Y basis); no check

An injected T state has error ``c_inj · p_2q`` (decision 51b): the two-qubit gates on the injected ion
act before the code protects it. It is the starting error of the injection design and of 15-to-1 inputs.

Runtime: ``Unit`` is one factory working through its phases, ``Supply`` the units of one kind at one
place with their stock queue. The schedulers give every live patch one round per sweep, add that
round's ``p_L`` to the patch's accumulator, then call ``Supply.step``.
"""

from __future__ import annotations

import math
import random
import warnings
from dataclasses import dataclass, field

from .config import FactoryConfig
from .hardware import HardwareModel
from .qec import ions_per_patch, p_logical

P_PASS_FLOOR = 1e-3             # a checked run's pass probability is not taken below this
BUFFER_CAP = 15                 # lower-level outputs a two-level unit keeps waiting (one run's worth)


def geometric_attempts(rng: random.Random, p: float) -> int:
    """Attempts up to and including the first success, each succeeding with probability p."""
    if p >= 1.0:
        return 1
    u = 1.0 - rng.random()                      # in (0, 1]
    return max(1, math.ceil(math.log(u) / math.log1p(-p)))


# --------------------------------------------------------------------------------------------
# Designs
# --------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Phase:
    name: str
    patch_ions: tuple[int, ...]     # live patches of the unit during this phase (ions each)
    dist: int                       # their code distance, for p_L
    rounds: float
    weight: float = 1.0             # share of the patches' summed p_L that reaches the state
    in_attempt: bool = False        # part of a checked attempt (repeats until the check passes)
    check: bool = False             # the attempt is checked at the end of this phase
    restart: int = 0                # phase a failed attempt restarts from
    inputs: int = 0                 # input states consumed in this phase (live beside the patches)
    input_ions: int = 0             # ions of one input patch
    idle_only: bool = False         # only the error added by waiting reaches the state: the phase's
                                    # error without waiting is already in its published figure
    pairs: bool = False             # the phase opens with a layer of transversal CNOTs between its
                                    # patches: in its first round they share visits two by two


@dataclass(frozen=True)
class Design:
    name: str
    kind: str                       # "cultivation", "distill" or "prep" (injection, Y state)
    phases: tuple[Phase, ...]
    d_out: int                      # distance of the output patch
    p_nom: float = 1.0              # pass probability of an attempt at the nominal input error
    e_pass: float = 0.0             # cultivation: published error of a state that passed
    e_in_fixed: float | None = None  # distillation without input patches: error of each input
    e_inject: float | None = None   # distillation with injected input patches: their starting error
    e_start: float = 0.0            # prep: error the state starts with (injection: c_inj·p_2q)
    rej_ratio: float = 0.0          # c_rej / c_out: patch errors that make the check fail
    lower: "Design | None" = None   # two-level designs: the design of the k lower units
    k: int = 0
    # cheap figures, no schedule (p_L at p_2q, no idle): for pruning, forecasts and lower bounds
    p_out_nom: float = 0.0
    lead: float = 0.0               # rounds from an empty unit to one output
    cycle: float = 0.0              # rounds of the top-level unit per output
    peak_ions: int = 0              # largest simultaneous footprint, ions
    max_patches: int = 0            # largest simultaneous number of patches

    @property
    def buffer_fed(self) -> bool:
        return self.lower is not None


def _finish(name: str, kind: str, phases: list[Phase], d_out: int, hw: HardwareModel, **kw) -> Design:
    """Fill in the cheap figures from the phases."""
    lower: Design | None = kw.get("lower")
    k = kw.get("k", 0)
    p_nom = kw.get("p_nom", 1.0)
    patch_part = sum(ph.weight * len(ph.patch_ions) * ph.rounds * p_logical(hw.p_2q, ph.dist, hw.A, hw.p_th)
                     for ph in phases if not ph.idle_only)
    own = sum(ph.rounds / (p_nom if ph.in_attempt else 1.0) for ph in phases)
    if kind == "cultivation":
        p_out = kw["e_pass"] + patch_part
    elif kind == "distill":
        p_out = 35.0 * _nominal_input(phases, hw, kw) ** 3 + patch_part
    else:
        p_out = kw.get("e_start", 0.0) + patch_part
    peak = max(sum(ph.patch_ions) + ph.inputs * ph.input_ions for ph in phases)
    n_max = max(len(ph.patch_ions) + ph.inputs for ph in phases)
    lead = own
    if lower is not None:
        lead += math.ceil(15 / k) * lower.lead
        peak += k * lower.peak_ions + BUFFER_CAP * ions_per_patch(lower.d_out)
        n_max += k * lower.max_patches + BUFFER_CAP
    return Design(name, kind, tuple(phases), d_out, p_out_nom=p_out, lead=lead, cycle=own,
                  peak_ions=peak, max_patches=n_max, **kw)


def _nominal_input(phases: list[Phase], hw: HardwareModel, kw: dict) -> float:
    if kw.get("e_in_fixed") is not None:
        return kw["e_in_fixed"]
    consume = next(ph for ph in phases if ph.inputs)
    extra = consume.rounds * p_logical(hw.p_2q, consume.dist, hw.A, hw.p_th)
    base = kw["lower"].p_out_nom if kw.get("lower") is not None else kw["e_inject"]
    return base + extra


# Published cultivation figures at p = 1e-3 (uniform depolarizing / SD6 noise, no idle errors).
CULTIVATION_TABLE: dict[tuple[str, int], dict] = {
    ("gsj", 3): {"p_out": 3e-6, "attempts": 4.0, "core_qubits": 15,
                 "source": "Gidney, Shutty & Jones 2024"},
    ("gsj", 5): {"p_out": 2e-9, "attempts": 100.0, "core_qubits": None,
                 "source": "Gidney, Shutty & Jones 2024"},
    ("sahay", 3): {"p_out": 1.3e-6, "attempts": 1.5, "core_qubits": 25,
                   "source": "Sahay et al. arXiv:2509.05212 (upper end of 7-13e-7)"},
    ("sahay", 5): {"p_out": 1e-9, "attempts": 10.0, "core_qubits": 47,
                   "source": "Sahay et al. arXiv:2509.05212"},
}
_TABLE_P = 1e-3
_WARNED: set = set()


def cultivation_design(hw: HardwareModel, cfg: FactoryConfig, variant: str, check_distance: int,
                       d_out: int) -> Design:
    """try: the cultivation core (its own small patch), repeated until its check passes; a state that
    passed has the published error, which assumes the core never waits. Ours waits between visits, so
    each round of the attempt that passed also adds what waiting costs: the power law at the check
    distance with the idle term, minus the same without it (our assumption; nothing is published).
    grow: escape into a distance-``d_out`` patch, each round adding that patch's p_L. Escape into a
    patch of our size is unpublished: both round counts are choices."""
    if (variant, check_distance) not in CULTIVATION_TABLE:
        raise ValueError(f"no cultivation figures for {variant} at check distance {check_distance}; "
                         f"options: {sorted(CULTIVATION_TABLE)}")
    if not (_TABLE_P / 2 <= hw.p_2q <= _TABLE_P * 2) and (variant, hw.p_2q) not in _WARNED:
        _WARNED.add((variant, hw.p_2q))
        warnings.warn(f"cultivation figures are published at p = 1e-3; p_2q = {hw.p_2q:g} is outside "
                      "a factor 2 of that, figures used unscaled", stacklevel=2)
    entry = CULTIVATION_TABLE[(variant, check_distance)]
    full = ions_per_patch(d_out)
    core = entry["core_qubits"] or full
    phases = [
        Phase("try", (core,), check_distance, float(cfg.rounds_per_attempt), weight=1.0,
              in_attempt=True, check=True, restart=0, idle_only=True),
        Phase("grow", (max(core, full),), d_out, float(cfg.escape_rounds), weight=1.0),
    ]
    return _finish(f"cultivation:{variant}:{check_distance}", "cultivation", phases, d_out, hw,
                   p_nom=1.0 / entry["attempts"], e_pass=entry["p_out"])


ENCODE_LAYERS = 4               # Wan: 4 layers of transversal CNOTs between the 16 patches
STEP_ROUNDS = 3.0               # rounds per step: each encoding layer, consume, measure
Y_READOUTS = 8                  # input patches read out in the Y basis: half of 15, rounded up
ENCODE_ROUNDS = ENCODE_LAYERS * STEP_ROUNDS


def encode_phases(code: tuple[int, ...], d_f: int, w: float) -> list[Phase]:
    """Encoding as four steps. Each opens with one layer of transversal CNOTs, and a CNOT needs both
    patches in the zone together, so in that round the 16 patches share visits two by two (8 pairs: the
    upper bound; a layer of the published circuit may leave patches out). Two plain rounds follow."""
    return [Phase(f"encode{i + 1}", code, d_f, STEP_ROUNDS, w, in_attempt=True, pairs=True)
            for i in range(ENCODE_LAYERS)]


def run_distance(hw: HardwareModel, d: int, e_in: float, rounds: float, weight: float,
                 override: int | None = None) -> int:
    """Decision 40: the smallest distance at which the run's own patch errors stay below the error it
    inherits from its inputs (35·e_in³); never above the data distance."""
    if override is not None:
        return min(int(override), d)
    target = 35.0 * e_in ** 3
    for df in range(3, d + 1, 2):
        if weight * 16 * rounds * p_logical(hw.p_2q, df, hw.A, hw.p_th) <= target:
            return df
    return d


def distill_design(hw: HardwareModel, cfg: FactoryConfig, d_out: int, shrink: bool = False,
                   lower_spec: dict | None = None, k: int = 0, level: int = 1) -> Design:
    """Wan's transversal 15-to-1 as phases (decisions 42-44).

    16 patches at the run's distance ``d_f``. Standard: encode (4 CNOT layers, 12 rounds), consume 15 input patches
    (3 rounds, each input paired with its code patch in a visit), measure (3 rounds), then the in-place
    Y-basis readout that replaces a conditional S (floor(d_f/2)+2 rounds, on the patches that need it
    and the output only), check. Shrink-and-measure: encode,
    measure (3 rounds), check; no input patches, each input having the physical T error. Then, if
    ``d_f < d_out``, the output (patch 0) grows to ``d_out``.

    Error rule: pass ≈ 1 − Σ e_in − c_rej·(patch part); error given a pass ≈ 35·e_in³ + patch part,
    the patch part being c_out/16 × the p_L of the 16 patches, summed over the rounds actually run.
    """
    w = cfg.c_out / 16.0
    lower: Design | None = None
    name = "15to1_shrink" if shrink else "15to1"
    if lower_spec is not None:
        # the lower units' output distance is the upper run's distance: fix it from a first estimate
        probe = build_design(lower_spec, hw, cfg, d_out, level=level - 1)
        e_nom = probe.p_out_nom
    else:
        e_nom = injection_error(hw, cfg)
    override = cfg.level_distances[level - 1] if len(cfg.level_distances) >= level else None
    n_rounds = ENCODE_ROUNDS + (STEP_ROUNDS if shrink else 2 * STEP_ROUNDS + d_out // 2 + 2)
    d_f = run_distance(hw, d_out, e_nom, n_rounds, w, override)
    ion = ions_per_patch(d_f)
    code = (ion,) * 16
    kw: dict = {"rej_ratio": (cfg.c_rej / cfg.c_out) if cfg.c_out else 0.0}
    if shrink:
        phases = encode_phases(code, d_f, w) + [
            Phase("measure", code, d_f, STEP_ROUNDS, w, in_attempt=True, check=True, restart=0)]
        kw["e_in_fixed"] = injection_error(hw, cfg)
    else:
        phases = encode_phases(code, d_f, w) + [
            Phase("consume", code, d_f, STEP_ROUNDS, w, in_attempt=True, inputs=15, input_ions=ion),
            Phase("measure", code, d_f, STEP_ROUNDS, w, in_attempt=True),
            # About half of the 15 inputs need an S before their readout; it is done as an in-place
            # Y-basis readout of that patch, floor(d_f/2)+2 rounds. The patches read out normally are
            # gone; the Y-basis ones (8: half of 15, rounded up) and the output, patch 0, stay until
            # all 15 results are in and the check can be made.
            Phase("y_readout", (ion,) * (1 + Y_READOUTS), d_f, float(d_f // 2 + 2), w, in_attempt=True,
                  check=True, restart=0)]
        if lower_spec is not None:
            lower = build_design(lower_spec, hw, cfg, d_f, level=level - 1)
            kw.update(lower=lower, k=int(k))
            if lower.kind == "cultivation":
                name = f"hybrid:k{int(k)}:" + lower.name.split(":", 1)[1]
            elif lower.lower is not None:
                name = f"three_level:k{int(k)}x{lower.k}"
            else:
                name = f"two_level:k{int(k)}"
        else:
            kw["e_inject"] = injection_error(hw, cfg)
    if d_f < d_out:
        phases.append(Phase("grow", (ions_per_patch(d_out),), d_f, float(cfg.growth_rounds), 1.0))
    e_in = _nominal_input(phases, hw, kw)
    rej = kw["rej_ratio"] * sum(ph.weight * 16 * ph.rounds * p_logical(hw.p_2q, d_f, hw.A, hw.p_th)
                                for ph in phases if ph.in_attempt)
    kw["p_nom"] = max(1e-3, 1.0 - 15.0 * e_in - rej)
    return _finish(name, "distill", phases, d_out, hw, **kw)


def injection_error(hw: HardwareModel, cfg: FactoryConfig) -> float:
    """Decision 51b: error of an injected T state, ``c_inj · p_2q``."""
    return cfg.c_inj * hw.p_2q


def injection_design(hw: HardwareModel, cfg: FactoryConfig, d: int) -> Design:
    """Decision 51: a physical T state injected into one patch, grown to distance ``d`` over
    ``growth_rounds`` rounds (the placeholder used for growing a distilled output); its error is the
    injection error plus the patch's p_L over those rounds. No check, no distillation."""
    return _finish("injection", "prep", [Phase("inject", (ions_per_patch(d),), d, float(cfg.growth_rounds))],
                   d, hw, e_start=injection_error(hw, cfg))


def max_patch_ions(des: Design) -> int:
    """The largest single patch a design ever puts in the zone."""
    m = max(max(max(ph.patch_ions), ph.input_ions) for ph in des.phases)
    if des.lower is not None:
        m = max(m, max_patch_ions(des.lower), ions_per_patch(des.lower.d_out))
    return max(m, ions_per_patch(des.d_out))


def y_design(hw: HardwareModel, d: int, c_Y: float = 1.0) -> Design:
    """Y = S|+⟩, prepared inside one patch in floor(d/2)+2 rounds; its error is ``c_Y`` times the
    patch's own p_L over those rounds (c_Y = 1 assumed; fitted by the Y-state simulation)."""
    return _finish("y_state", "prep",
                   [Phase("prep", (ions_per_patch(d),), d, float(d // 2 + 2), weight=c_Y)], d, hw)


def build_design(spec: dict, hw: HardwareModel, cfg: FactoryConfig, d: int, level: int = 0) -> Design:
    """One catalogue entry, built for data distance ``d``."""
    kind = spec["design"]
    if kind == "injection":
        return injection_design(hw, cfg, d)
    if kind == "cultivation":
        return cultivation_design(hw, cfg, spec.get("variant", cfg.variant),
                                  int(spec.get("check_distance", cfg.check_distance)), d)
    if kind == "15to1":
        return distill_design(hw, cfg, d, level=level or 1)
    if kind == "15to1_shrink":
        return distill_design(hw, cfg, d, shrink=True, level=level or 1)
    if kind == "hybrid":
        lower = {"design": "cultivation", "variant": spec.get("variant", cfg.variant),
                 "check_distance": spec.get("check_distance", cfg.check_distance)}
        return distill_design(hw, cfg, d, lower_spec=lower, k=spec.get("k", cfg.lower_units), level=1)
    if kind == "two_level":
        return distill_design(hw, cfg, d, lower_spec={"design": "15to1"}, k=spec.get("k", cfg.lower_units),
                              level=2)
    if kind == "three_level":
        mid = {"design": "two_level", "k": spec.get("k_lower", cfg.lower_units)}
        return distill_design(hw, cfg, d, lower_spec=mid, k=spec.get("k", cfg.lower_units), level=3)
    raise ValueError(f"unknown factory design {kind!r}")


def design_specs(cfg: FactoryConfig) -> list[dict]:
    """The designs the solver scans: the catalogue if one is given, else the single configured type."""
    if cfg.catalogue:
        out = []
        for entry in cfg.catalogue:
            ks = entry.get("k")
            if isinstance(ks, (list, tuple)):
                out += [{**entry, "k": int(k)} for k in ks]
            else:
                out.append(dict(entry))
        return out
    if cfg.type == "cultivation":
        return [{"design": "cultivation", "variant": cfg.variant, "check_distance": cfg.check_distance}]
    if cfg.levels == 1:
        return [{"design": "15to1"}]
    if cfg.levels == 2:
        return [{"design": "two_level", "k": cfg.lower_units}]
    if cfg.levels == 3:
        return [{"design": "three_level", "k": cfg.lower_units, "k_lower": cfg.lower_units}]
    raise ValueError("distillation levels must be 1, 2 or 3")


def spec_label(spec: dict) -> str:
    parts = [spec["design"]] + [f"{k}={spec[k]}" for k in ("variant", "check_distance", "k", "k_lower")
                                 if k in spec]
    return " ".join(parts)


@dataclass(frozen=True)
class FactoryChoice:
    """One catalogue entry on one machine; ``design(d)`` builds (and caches) it for a data distance."""

    spec: dict
    hw: HardwareModel
    cfg: FactoryConfig
    _cache: dict = field(default_factory=dict, compare=False, repr=False)

    @property
    def name(self) -> str:
        return spec_label(self.spec)

    def design(self, d: int) -> Design:
        if d not in self._cache:
            self._cache[d] = build_design(self.spec, self.hw, self.cfg, d)
        return self._cache[d]


@dataclass(frozen=True)
class YStateSupply:
    hw: HardwareModel
    name: str = "y_state"
    c_Y: float = 1.0

    def design(self, d: int) -> Design:
        return y_design(self.hw, d, self.c_Y)


def make_factory(cfg: FactoryConfig, hw: HardwareModel) -> FactoryChoice:
    """The first (or only) design of the configuration."""
    return FactoryChoice(design_specs(cfg)[0], hw, cfg)


def factory_choices(cfg: FactoryConfig, hw: HardwareModel) -> list[FactoryChoice]:
    return [FactoryChoice(spec, hw, cfg) for spec in design_specs(cfg)]


def prune_designs(designs: list[Design], e_need: float) -> tuple[list[int], dict[int, str]]:
    """Decision 45: drop designs whose best output (cheap formula) cannot reach the error a state may
    carry, then designs that are no smaller, no faster and no better than another survivor.
    Returns the indices kept and, for the others, the reason."""
    dropped: dict[int, str] = {}
    alive = []
    for i, des in enumerate(designs):
        if des.p_out_nom > e_need:
            dropped[i] = (f"factory design pruned: best output error {des.p_out_nom:.2e} exceeds the "
                          f"{e_need:.2e} a state may carry")
        else:
            alive.append(i)
    keep = []
    for i in alive:
        a = designs[i]
        beaten = None
        for j in alive:
            b = designs[j]
            if j == i or j in dropped:
                continue
            no_worse = b.peak_ions <= a.peak_ions and b.lead <= a.lead and b.p_out_nom <= a.p_out_nom
            better = b.peak_ions < a.peak_ions or b.lead < a.lead or b.p_out_nom < a.p_out_nom
            if no_worse and (better or j < i):
                beaten = b.name
                break
        if beaten:
            dropped[i] = f"factory design pruned: {beaten} is no larger, no slower and no worse"
        else:
            keep.append(i)
    return keep, dropped


# --------------------------------------------------------------------------------------------
# Runtime: states, units, supply
# --------------------------------------------------------------------------------------------

class Acc:
    """A running error."""

    __slots__ = ("e",)

    def __init__(self, e: float = 0.0) -> None:
        self.e = e


class State(Acc):
    """A finished helper state: its running error, an identity, and (tiled chip) where it sits."""

    __slots__ = ("sid", "slot", "tile")

    def __init__(self, e: float, sid: int) -> None:
        self.e = e
        self.sid = sid
        self.slot = None
        self.tile = None


class Ids:
    """Identity numbers for the states of one schedule."""

    def __init__(self) -> None:
        self.n = 0

    def next(self) -> int:
        self.n += 1
        return self.n - 1


# One live patch as the schedulers see it: (ions, key, trace name, distance, accumulator, weight).
# A negative distance marks a patch of an ``idle_only`` phase (see ``patch_error``).
Item = tuple


def patch_error(pe: float, dist: int, A: float, p_th: float, p_2q: float) -> float:
    """The error one round of a helper or factory patch adds to its state: p_L at the patch's own
    p_eff; for a patch of an ``idle_only`` phase (negative ``dist``), only the part waiting adds."""
    if dist < 0:
        return p_logical(pe, -dist, A, p_th) - p_logical(p_2q, -dist, A, p_th)
    return p_logical(pe, dist, A, p_th)


class Unit:
    """One factory working through its design's phases."""

    def __init__(self, design: Design, uid: tuple, sup: "Supply", out_kind: str) -> None:
        self.design = design
        self.uid = uid
        self.sup = sup
        self.out_kind = out_kind                 # "T", "Y", or "B" (a lower unit feeding a buffer)
        self.phase = -1                          # -1: idle
        self.prog = 0.0
        self.need = 0.0
        self.run = Acc()                         # patch errors of the attempt (then the state's error)
        self.inputs: list[Acc] = []
        self.wait_inputs = False
        self.retry = False                       # expected mode: extra attempts beyond the nominal number
        self.held: State | None = None           # finished output with nowhere to go yet
        self.orders = 0                          # outputs asked for and not yet finished
        self.buffer: list[State] = []
        self.active = 0.0                        # rounds worked
        self.made: list[float] = []              # ``active`` at each finished state
        self.scale = design.p_nom if sup.rng is None else 1.0
        self.max_orders = 2 if design.buffer_fed else 1
        self.lowers = ([Unit(design.lower, uid + ("L", i), sup, "B") for i in range(design.k)]
                       if design.lower is not None else [])
        self.out_ions = ions_per_patch(design.d_out)

    # ---- what is live ---------------------------------------------------------------------------
    def items(self, groups: list, singles: list) -> None:
        des = self.design
        name = "Yprep" if self.out_kind == "Y" else "factory"
        for low in self.lowers:
            low.items(groups, singles)
        for st in self.buffer:
            singles.append((self.lowers[0].out_ions, ("B", st.sid), "factory", des.lower.d_out, st, 1.0))
        if self.held is not None:
            hk = self.out_kind
            singles.append((self.out_ions, (hk, self.held.sid),
                            {"T": "Tstock", "Y": "Ystock", "B": "factory"}[hk], des.d_out, self.held, 1.0))
        if self.phase < 0:
            return
        ph = des.phases[self.phase]
        w = ph.weight * (self.scale if ph.in_attempt and not self.wait_inputs else 1.0)
        if self.retry:
            w = 0.0                              # failed attempts leave nothing in the state that passes
        dist = -ph.dist if ph.idle_only else ph.dist
        run = [(x, ("F", self.uid, j), name, dist, self.run, w) for j, x in enumerate(ph.patch_ions)]
        if ph.inputs and self.inputs:
            # consume: a transversal CNOT between each input and its code patch, then rounds. In the
            # CNOT round each input shares a visit with its code patch; afterwards they are singles.
            w_in = self.scale
            ins = []
            for j, acc in enumerate(self.inputs):
                key = ("B", acc.sid) if isinstance(acc, State) else ("Fi", self.uid, j)
                ins.append((ph.input_ions, key, "factory", ph.dist, acc, w_in))
            if self._cnot_round():
                paired = min(len(ins), len(run) - 1)
                singles.append(run[0])
                groups.extend([run[j + 1], ins[j]] for j in range(paired))
                singles.extend(run[paired + 1:])
                singles.extend(ins[paired:])
            else:
                singles.extend(run)
                singles.extend(ins)
        elif ph.pairs and self._cnot_round():
            groups.extend([run[j], run[j + 1]] for j in range(0, len(run) - 1, 2))
            singles.extend(run[len(run) - len(run) % 2:])
        else:
            singles.extend(run)

    def _cnot_round(self) -> bool:
        """Is the coming round the one that follows this phase's layer of transversal CNOTs?"""
        return self.prog < 1.0 - 1e-12 and not self.wait_inputs and not self.retry

    # ---- orders ---------------------------------------------------------------------------------
    def pending(self) -> int:
        return self.orders + (1 if self.held is not None else 0)

    def can_accept(self) -> bool:
        return self.pending() < self.max_orders

    def request(self) -> None:
        self.orders += 1
        self.sup.version += 1

    def remaining(self) -> float:
        """Nominal rounds until this unit's current state is finished (inf when idle)."""
        if self.phase < 0:
            return 0.0 if self.held is not None else math.inf
        left = self.need - self.prog
        for i in range(self.phase + 1, len(self.design.phases)):
            left += self._need(i)
        return left

    def _need(self, i: int) -> float:
        ph = self.design.phases[i]
        return ph.rounds / self.scale if ph.in_attempt else ph.rounds

    def _inputs_coming(self, within: float) -> int:
        return len(self.buffer) + sum(1 for low in self.lowers if low.remaining() <= within)

    def try_begin(self) -> None:
        """Start the next state if one is ordered and nothing blocks. A two-level unit starts its
        encode phase early enough to finish as its 15th input arrives (decision 44)."""
        if self.lowers:
            self._order_lowers()
            for low in self.lowers:
                low.try_begin()
        if self.phase >= 0 or self.orders == 0 or self.held is not None:
            return
        if self.lowers:
            consume = next(i for i, ph in enumerate(self.design.phases) if ph.inputs)
            before = sum(self._need(i) for i in range(consume))
            if self._inputs_coming(before) < 15:
                return
        self.run = Acc(self.design.e_start)
        self.inputs = []
        self._enter(0)

    def _order_lowers(self) -> None:
        fed = 1 if (self.phase >= 0 and self.inputs) or self._past_consume() else 0
        wanted = min(15 * max(0, self.orders - fed), BUFFER_CAP)
        have = len(self.buffer) + sum(low.pending() for low in self.lowers)
        for low in self.lowers:
            if have >= wanted:
                break
            if low.pending() == 0:
                low.request()
                have += 1

    def _past_consume(self) -> bool:
        if self.phase < 0:
            return False
        consume = next((i for i, ph in enumerate(self.design.phases) if ph.inputs), None)
        return consume is not None and self.phase > consume

    # ---- one round ------------------------------------------------------------------------------
    def step(self) -> None:
        """Called after every live patch of the unit has had its round."""
        for low in self.lowers:
            low.step()
            if low.held is not None and len(self.buffer) < BUFFER_CAP:
                self.buffer.append(low.held)
                low.held = None
                self.sup.version += 1
        if self.phase < 0:
            self.prog = 0.0
            return
        if self.wait_inputs:
            if self._take_inputs():
                self.wait_inputs = False
                self.sup.version += 1
            return
        ph0 = self.design.phases[self.phase]
        if (ph0.pairs or ph0.inputs) and self._cnot_round():
            self.sup.version += 1                    # the CNOT round is over: the next round is laid out differently
        self.prog += 1.0
        self.active += 1.0
        while self.phase >= 0 and not self.wait_inputs and self.prog >= self.need - 1e-12:
            self.prog -= self.need
            self._end_phase()

    def advance_quiet(self) -> None:
        """A round in which nothing can happen (the caller checked ``quiet_rounds``)."""
        for low in self.lowers:
            low.advance_quiet()
        if self.phase >= 0 and not self.wait_inputs:
            self.prog += 1.0
            self.active += 1.0

    def quiet_rounds(self) -> float:
        """Rounds that can pass before anything happens in this unit."""
        q = math.inf
        for low in self.lowers:
            q = min(q, low.quiet_rounds())
        if self.phase < 0:
            return 0.0 if (self.orders and self.held is None) else q
        if self.wait_inputs:
            return q
        ph = self.design.phases[self.phase]
        if (ph.pairs or ph.inputs) and self._cnot_round():
            return 0.0                               # the next round is laid out differently
        return min(q, math.ceil(self.need - self.prog - 1e-12) - 1)

    def _enter(self, i: int) -> None:
        self.phase = i
        self.need = self._need(i)
        ph = self.design.phases[i]
        if ph.inputs:
            if self.design.buffer_fed:
                self.wait_inputs = not self._take_inputs()
                if self.wait_inputs:
                    self.prog = 0.0
            else:
                self.inputs = [Acc(self.design.e_inject) for _ in range(ph.inputs)]
        self.sup.version += 1

    def _take_inputs(self) -> bool:
        if len(self.buffer) < 15:
            return False
        self.inputs = self.buffer[:15]               # oldest first
        del self.buffer[:15]
        return True

    def _end_phase(self) -> None:
        des = self.design
        ph = des.phases[self.phase]
        if ph.inputs and des.buffer_fed:
            pass                                     # inputs are measured; their errors are fixed now
        if ph.check and self.retry:
            self.retry = False                       # the extra attempts are done; the state passed
        elif ph.check:
            if des.kind == "cultivation":
                p_pass, e_out = des.p_nom, min(1.0, des.e_pass + self.run.e)
            else:
                if des.e_in_fixed is not None:
                    e_sum, e_mean = 15.0 * des.e_in_fixed, des.e_in_fixed
                else:
                    e_sum = sum(a.e for a in self.inputs)
                    e_mean = e_sum / max(1, len(self.inputs))
                p_pass = max(P_PASS_FLOOR, 1.0 - e_sum - des.rej_ratio * self.run.e)
                e_out = min(1.0, 35.0 * e_mean ** 3 + self.run.e)
                if p_pass <= P_PASS_FLOOR:
                    # the inputs of this run are too poor for its check ever to pass: the schedule
                    # would wait about 1/P_PASS_FLOOR attempts and end as a stall. Say so at once.
                    self.sup.hopeless = True
            rng = self.sup.rng
            if rng is not None and rng.random() >= p_pass:
                self.run = Acc()                     # failed: the attempt and its inputs are lost
                self.inputs = []
                self.prog = 0.0
                self._enter(ph.restart)
                return
            self.run = Acc(e_out)
            self.inputs = []
            if rng is None and p_pass < des.p_nom * (1 - 1e-9):
                # Expected mode: the attempt phases lasted their mean time at the nominal pass rate.
                # The inputs this run really had were worse, so more attempts are needed on average:
                # the unit's patches stay live for the difference (decision 39: time follows the
                # actual pass probability).
                attempt = sum(q.rounds for q in des.phases[ph.restart:self.phase + 1])
                self.retry = True
                self.need = attempt * (1.0 / p_pass - 1.0 / des.p_nom)
                self.sup.version += 1
                return
        if self.phase + 1 < len(des.phases):
            self._enter(self.phase + 1)
            return
        self.held = State(min(1.0, self.run.e), self.sup.ids.next())
        # the state is the unit's patch 0 under a new name: it has not moved (zone residency, idle clock)
        self.sup.births.append(((self.out_kind, self.held.sid), ("F", self.uid, 0)))
        self.made.append(self.active)
        self.orders -= 1
        self.phase = -1
        self.run = Acc()
        self.sup.version += 1


class Supply:
    """The units of one kind (magic or Y) at one place, with their stock queue (oldest first).

    ``step`` gives every unit its round's bookkeeping and moves finished states into the stock while
    ``admit`` allows (the stock cap; on the tiled chip, a free slot). ``order`` places new orders:
    just in time (decision 38), a unit starts a state only when the forecast demand over the lead
    time exceeds the states in stock and in progress; otherwise every free unit keeps producing.
    """

    def __init__(self, design: Design, n_units: int, kind: str, rng: random.Random | None, ids: Ids,
                 uid: tuple = (), admit=None, jit: bool = True, cap: int = 1 << 30) -> None:
        self.design = design
        self.kind = kind
        self.rng = rng
        self.ids = ids
        self.version = 0
        self.hopeless = False                    # a unit's check cannot pass (pass probability at its floor)
        self.births: list[tuple] = []            # (state key, key of the patch it was), since last read
        self.jit = jit
        self.cap = cap
        self.stock: list[State] = []
        self.admit = admit or (lambda st: len(self.stock) < self.cap)
        self.units = [Unit(design, uid + (kind, u), self, kind) for u in range(n_units)]

    def items(self, groups: list, singles: list) -> None:
        for u in self.units:
            u.items(groups, singles)

    def pending(self) -> int:
        return sum(u.pending() for u in self.units)

    def step(self) -> None:
        for u in self.units:
            u.step()
        self.release()

    def release(self) -> None:
        for u in self.units:
            if u.held is not None and self.admit(u.held):
                self.stock.append(u.held)
                u.held = None
                self.version += 1

    def order(self, demand: int, supply: int | None = None) -> int:
        """Place orders; returns the supply counted (stock + in progress) after ordering."""
        have = (len(self.stock) + self.pending()) if supply is None else supply
        for u in self.units:
            if self.jit:
                if demand <= have:
                    break
                if u.can_accept():
                    u.request()
                    have += 1
            elif u.pending() == 0:
                u.request()
                have += 1
        for u in self.units:
            u.try_begin()
        return have

    def quiet_rounds(self) -> float:
        return min((u.quiet_rounds() for u in self.units), default=math.inf)

    def advance_quiet(self) -> None:
        for u in self.units:
            u.advance_quiet()

    def made(self) -> list[float]:
        return [x for u in self.units for x in u.made]


class Demand:
    """Forecast of helper-state demand from the circuit (decision 38).

    A patch runs at most one operation per sweep, so the operation ``j`` places ahead in a patch's own
    chain cannot run sooner than ``j`` sweeps from now. The T gates (or S gates) among each patch's
    next ``L + 1`` operations therefore bound the states that can be consumed within ``L`` sweeps:
    producing for them never makes an operation wait that continuous production would have served.
    """

    def __init__(self, ops: list, chain: dict[int, list[int]], kinds: tuple[str, ...] = ("T", "S")) -> None:
        # prefix[kind][p][i] = operations of that kind among the first i of patch p's chain
        self.prefix: dict[str, dict[int, list[int]]] = {k: {} for k in kinds}
        for p, ids in chain.items():
            for k in kinds:
                acc, run = [0], 0
                for oid in ids:
                    run += ops[oid].kind == k and ops[oid].patches[0] == p
                    acc.append(run)
                if run:
                    self.prefix[k][p] = acc

    def per_patch(self, kind: str, ptr: dict[int, int], L: int):
        """(patch, operations of ``kind`` among its next L + 1) for every patch that has any."""
        for p, acc in self.prefix[kind].items():
            i = ptr[p]
            n = acc[min(len(acc) - 1, i + L + 1)] - acc[i]
            if n:
                yield p, n

    def count(self, kind: str, ptr: dict[int, int], L: int) -> int:
        return sum(n for _, n in self.per_patch(kind, ptr, L))
