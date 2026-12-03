"""The sweep scheduler (docs/scheduler.md).

Builds the run sweep by sweep. In each sweep:

  1. find ready operations: previous operation on each patch done, helper (magic / Y state) in
     stock, and no blocking S correction pending;
  2. order them by priority: longest remaining path to the end of the circuit first;
  3. place them, each with its partner patch, at most one operation per patch per sweep;
  4. pack every live patch into visits (zone capacity S ions), groups first, fullest first;
  5. advance time by the sum of the visit times, charge one QEC round to every live patch at its own
     p_eff (decision 35: p_2q + idle/T2, idle being the time since that patch's last round ended),
     update supply and stock, and record everything.

Errors (decisions 35-37): a data patch's rounds go to P_mem. Every helper state carries a running
error (factories.py): what its factory left, plus the p_L of each round it waits and of its
consumption round; that total is booked into P_T or P_Y when the state is consumed, oldest first.

Rules (decisions 10-14, 20): every live patch gets one round per sweep; a two-patch operation puts
both patches in the same visit, its layer at the start and the visit's round after; after a T
gadget the decoder waits k rounds plus t_reaction, and the pending S blocks only the next gates that
do not commute with S (H, X-basis measurement, CNOT with the patch as target).

S corrections: half the T gadgets need their S. With ``s_correction_policy = alternate`` every
other T gadget needs one (1st, 3rd, ...); with ``always`` every one does (worst case); with
``random`` each T gadget draws it with probability 1/2.

Factory output: with ``factory_output = expected`` every checked attempt lasts its mean time; with
``random`` each attempt is drawn pass/fail. Random draws use the ``rng`` passed in, so one seed gives
one reproducible run; the solver averages seeds. Factories start a state only when demand is forecast
within its lead time (decision 38, ``just_in_time``), and only the patches of the phase a factory is
running are live (decision 46).

Speed: an idle sweep (nothing ran, nothing happened in any factory, the zone ended as it began) is
repeated by the following sweeps until a decoder window resolves or a factory reaches its next phase;
those sweeps are accounted for without being rebuilt (``skip_idle``, on by default; results agree to
rounding). Per-sweep records are kept only for traces; the profile summary uses running totals.

Round interval (decision 71, ``intervals.py``): with ``round_interval: tuned`` an idle patch skips
sweeps while the time since its last round is below τ*, and its next round is charged for the whole
gap. A sweep in which every patch skips has no visits and lasts until the first patch is due. A
repeated idle sweep (above) stops where a skipping patch becomes due.
"""

from __future__ import annotations

import math
import random
from collections import Counter, defaultdict
from dataclasses import dataclass, field

from .config import ModelConfig
from .decoder import DecoderModel
from .factories import Demand, FactoryChoice, Ids, Supply, YStateSupply, max_patch_ions, patch_error
from .hardware import HardwareModel
from .erasure import ErasureScale
from .intervals import RoundInterval
from .lowering import LogicalOp, LoweredCircuit
from .qec import ions_per_patch, p_logical, p_th_eff

TWO_PATCH_KINDS = {"CNOT", "T", "S", "S_CORR"}       # contain a two-qubit layer
HELPER = {"T": "T", "S": "Y", "S_CORR": "Y"}         # which helper state an operation consumes
ONE_Q_LAYER_KINDS = {"H", "MEAS_X"}                   # add a single-qubit layer


def blocks_on(op: LogicalOp, patch: int) -> bool:
    """Does ``op`` fail to commute with an S on ``patch``? Then it must wait for a pending S."""
    if op.kind in ("H", "MEAS_X"):
        return True
    if op.kind == "CNOT":
        return patch == op.patches[1]        # target side does not commute with S
    return False                             # T, S, MEAS_Z, INIT, CNOT control


@dataclass
class Correction:
    t_op: int
    resolve_sweep: int                       # sweep whose end completes the k-round window
    needs_S: bool
    resolve_time: float | None = None        # end of that sweep + t_reaction
    s_done: bool = False

    def resolved(self, t: float) -> bool:
        return self.resolve_time is not None and t >= self.resolve_time - 1e-15


@dataclass
class SweepRecord:
    index: int
    start: float
    duration: float
    n_visits: int
    live_patches: int
    live_ions: int
    zone_fill: float                 # mean ions per visit / S
    T_consumed: int
    Y_consumed: int
    T_stock: int
    Y_stock: int
    ops_executed: int
    p_eff: float
    n_cycles: int = 0                # tiled chip: lockstep cycles in the sweep
    t_move: float = 0.0              # tiled chip: time in move phases


@dataclass
class VisitRecord:
    sweep: int
    index: int
    start: float
    duration: float
    ions: int
    items: list[str]
    ops: list[str]
    tile: int = 0


@dataclass
class ScheduleResult:
    feasible: bool
    reason: str = ""
    runtime: float = 0.0
    n_sweeps: int = 0
    peak_ions: int = 0
    peak_breakdown: dict[str, int] = field(default_factory=dict)
    avg_ions: float = 0.0            # live ions weighted by time (decision 62c)
    qubit_profile: list = field(default_factory=list)   # [start, data, factory, y_units, stock] segments
    P_mem: float = 0.0
    P_T: float = 0.0                 # running errors of the magic states consumed (decision 36)
    P_Y: float = 0.0                 # the same for Y states
    factory_design: str = ""
    zone_peak_ions: int = 0          # fullest visit, ions: the zone the schedule actually used
    P_mem_idle: float = 0.0
    P_mem_active: float = 0.0
    mean_p_eff: float = 0.0
    n_T: int = 0
    n_S_gates: int = 0
    n_S_corrections: int = 0
    min_t_sweep: float = 0.0
    max_t_sweep: float = 0.0
    t_reaction: float = 0.0
    decoder_throughput_ok: bool = True
    lower_bound: dict[str, float] = field(default_factory=dict)
    bottleneck_shares: dict[str, float] = field(default_factory=dict)
    profile_summary: dict[str, dict[str, float]] = field(default_factory=dict)
    transport_time: float = 0.0      # tiled chip: total time in move phases
    n_cross_tile: int = 0            # tiled chip: CNOTs between tiles (one patch travelled)
    n_returns: int = 0               # of those, travellers that went back (balance limit)
    n_deliveries: int = 0            # factory tiles: magic states delivered to data tiles
    layout: dict = field(default_factory=dict)
    interval: dict = field(default_factory=dict)       # tuned round interval (decision 71k); {} every sweep
    tile_wait_cycles: list = field(default_factory=list)   # tiled chip: per tile, lockstep cycles spent waiting
                                                           # for the busiest tile (decision 71f)
    sweeps: list[SweepRecord] = field(default_factory=list)
    visits: list[VisitRecord] = field(default_factory=list)


def _priorities(ops: list[LogicalOp], k: int) -> list[float]:
    """Remaining critical-path length from each op (T weighted by k: its decode window)."""
    succ: dict[int, list[int]] = defaultdict(list)
    for op in ops:
        for dep in op.deps:
            succ[dep].append(op.id)
    prio = [0.0] * len(ops)
    for op in reversed(ops):
        w = float(k) if op.kind == "T" else 1.0
        prio[op.id] = w + max((prio[s] for s in succ[op.id]), default=0.0)
    return prio


def _lower_bounds(ops: list[LogicalOp], hw: HardwareModel, d: int, n_T: int, n_Y: int,
                  F_T: int, F_Y: int, exp_T: float, exp_Y: float, t_reaction: float,
                  T_rounds: float | None = None, t_min: float | None = None) -> dict:
    """max(critical path, T count ÷ supply rate, reaction depth × t_reaction) (decision 23).

    ``T_rounds``: with drawn factory output, the factory rounds by which the n_T-th state was
    complete in this run (pauses excluded); it replaces ceil(n_T/F_T)·exp_T, which a lucky run beats.
    ``t_min``: the shortest possible sweep (default: the shortest v1.1 visit).
    """
    if t_min is None:
        t_min = hw.min_visit_time(d)
    depth = [0] * len(ops)
    rdepth = [0] * len(ops)
    by_id = {op.id: op for op in ops}
    for op in ops:
        depth[op.id] = 1 + max((depth[x] for x in op.deps), default=0)
        best = 0
        for dep in op.deps:
            dop = by_id[dep]
            shared = set(dop.patches) & set(op.patches)
            add = 1 if dop.kind == "T" and any(blocks_on(op, p) for p in shared) else 0
            best = max(best, rdepth[dep] + add)
        rdepth[op.id] = best
    cp = max(depth, default=0) * t_min
    if T_rounds is not None:
        sup_T = T_rounds * t_min if n_T and F_T else 0.0
    else:
        sup_T = math.ceil(n_T / F_T) * exp_T * t_min if n_T and F_T else 0.0
    sup_Y = math.ceil(n_Y / F_Y) * exp_Y * t_min if n_Y and F_Y else 0.0
    react = max(rdepth, default=0) * t_reaction
    return {"critical_path": cp, "T_supply": sup_T, "Y_supply": sup_Y, "reaction": react,
            "bound": max(cp, sup_T, sup_Y, react)}


def _pack(groups: list[list[tuple[int, str]]], singles: list[tuple[int, str]], cap: float):
    """First-fit-decreasing packing of patches (ions, label) into visits of ``cap`` ions.
    Groups must stay together. Returns a list of bins: [ions_used, group_indices, labels].

    Items of equal size are common (patches of one distance). A bin that had no room for one of them
    has none for the next, so the search for the next resumes at the bin the last one went into; the
    bins are the same as with a search from the first bin every time."""
    bins: list[list] = []
    sizes = [sum(x[0] for x in g) for g in groups]
    order = sorted(range(len(groups)), key=lambda i: -sizes[i])
    prev, start = None, 0
    for gi in order:
        size = sizes[gi]
        if size != prev:
            prev, start = size, 0
        for k in range(start, len(bins)):
            b = bins[k]
            if b[0] + size <= cap:
                b[0] += size
                b[1].append(gi)
                b[2].extend(lbl for _, lbl in groups[gi])
                start = k
                break
        else:
            bins.append([size, [gi], [lbl for _, lbl in groups[gi]]])
            start = len(bins) - 1
    prev, start = None, 0
    for ions, lbl in sorted(singles, key=lambda x: -x[0]):
        if ions != prev:
            prev, start = ions, 0
        for k in range(start, len(bins)):
            b = bins[k]
            if b[0] + ions <= cap:
                b[0] += ions
                b[2].append(lbl)
                start = k
                break
        else:
            bins.append([ions, [], [lbl]])
            start = len(bins) - 1
    return bins


class RunningSum:
    """Running total, count and peak of a per-sweep quantity, so the scheduler needs no per-sweep list.

    The total equals, bit for bit, the builtin ``sum()`` over the same values in the same order:
    ints are added exactly, floats with the compensated (Neumaier) summation CPython uses since 3.12.
    As in ``sum()``, a leading run of ints is totalled exactly as an int and the first float is added
    to it plainly; compensation starts after that.
    """

    __slots__ = ("i", "f", "c", "n", "peak")

    def __init__(self) -> None:
        self.i = 0          # exact total while only ints have been added
        self.f = None       # float total, from the first float on
        self.c = 0.0
        self.n = 0
        self.peak = None

    def add(self, x) -> None:
        if self.n == 0 or x > self.peak:
            self.peak = x
        self.n += 1
        if self.f is None:
            if isinstance(x, int):
                self.i += x
            else:
                self.f = self.i + x
            return
        if isinstance(x, int):
            self.f += x
            return
        t = self.f + x
        if abs(self.f) >= abs(x):
            self.c += (self.f - t) + x
        else:
            self.c += (x - t) + self.f
        self.f = t

    def total(self) -> float:
        if self.f is None:
            return float(self.i)
        return self.f + self.c if (self.c and math.isfinite(self.c)) else self.f

    def summary(self) -> dict[str, float]:
        """{"avg", "peak"} as the scheduler reports it ({} when nothing was added)."""
        return {"avg": self.total() / self.n, "peak": self.peak} if self.n else {}


PROFILE_COLUMNS = ("data", "factory", "y_units", "stock")


class QubitProfile:
    """Live ions over time (decision 62c), in four kinds (decision 64): data patches, T factories at
    work, Y-preparation units at work, and finished states in stock (magic and Y). Segments
    (start, data, factory, y_units, stock) are merged while the counts repeat; the ion-seconds total
    gives the time-weighted average."""

    __slots__ = ("segs", "ion_seconds", "t")

    def __init__(self) -> None:
        self.segs: list[tuple] = []
        self.ion_seconds = 0.0
        self.t = 0.0

    def add(self, dt: float, data: int, factory: int, y_units: int, stock: int) -> None:
        counts = (data, factory, y_units, stock)
        if not self.segs or self.segs[-1][1:] != counts:
            self.segs.append((self.t,) + counts)
        self.ion_seconds += dt * sum(counts)
        self.t += dt

    def average(self) -> float:
        return self.ion_seconds / self.t if self.t else 0.0

    def samples(self, limit: int = 1000) -> list[list]:
        """At most about ``limit`` segments as [start, data, factory, y_units, stock]: the run is cut
        into ``limit`` equal time bins and each keeps its segment with the most ions, so the peak survives."""
        segs = self.segs
        if len(segs) <= limit or not self.t:
            return [list(x) for x in segs]
        width = self.t / limit
        best: dict[int, tuple] = {}
        for x in segs:
            b = min(limit - 1, int(x[0] / width))
            if b not in best or sum(x[1:]) > sum(best[b][1:]):
                best[b] = x
        return [list(best[b]) for b in sorted(best)]


def close_windows(pending: dict[int, list[Correction]], sweep: int, time_end: float,
                  t_reaction: float) -> None:
    """Decoder windows that close at the end of ``sweep``; drop corrections that are finished."""
    empty = []
    for p, corrs in pending.items():
        for corr in corrs:
            if corr.resolve_time is None and corr.resolve_sweep <= sweep:
                corr.resolve_time = time_end + t_reaction
        kept = [c for c in corrs
                if not (c.resolve_time is not None and time_end >= c.resolve_time
                        and (not c.needs_S or c.s_done))]
        if kept:
            pending[p] = kept
        else:
            empty.append(p)
    for p in empty:
        del pending[p]


def y_demand(demand: Demand, ptr: dict, L: int, pending: dict, policy: str) -> int:
    """Y states that can be consumed within ``L`` sweeps: S gates, open S corrections, and the
    corrections of the T gadgets in reach (half of them, their expected number, unless every T
    gadget is charged one with ``always``). A shortfall costs a wait, never correctness."""
    n_T = demand.count("T", ptr, L)
    open_corr = sum(1 for cs in pending.values() for c in cs if c.needs_S and not c.s_done)
    return demand.count("S", ptr, L) + open_corr + (n_T if policy == "always" else (n_T + 1) // 2)


HELPER_NAMES = {"T", "Y", "Tstock", "Ystock", "Yprep"}     # trace names counted as helper qubits


def schedule(lc: LoweredCircuit, hw: HardwareModel, model: ModelConfig, d: int, F_T: int,
             F_Y: int, factory: FactoryChoice, y_supply: YStateSupply, decoder: DecoderModel,
             record_trace: bool = False, max_sweeps: int = 2_000_000,
             rng: random.Random | None = None, skip_idle: bool = True,
             error_limit: float | None = None) -> ScheduleResult:
    """``error_limit`` (decision 66): stop, as rejected, once P_mem + P_T + P_Y passes it.

    ``skip_idle``: after an idle sweep (nothing ran, nothing happened in any factory, the zone ended
    as it began) the next sweeps repeat it until something changes (a factory reaching its next phase,
    a decoder window resolving), so they are accounted for without being rebuilt. A traced run
    (``record_trace``) builds every sweep; the results agree to rounding."""
    if model.rounds_per_cnot != 1 or model.n_buf != 1:
        raise NotImplementedError("v1 implements rounds_per_cnot = 1 and n_buf = 1 only")
    if model.scheduling_policy != "critical_path":
        raise NotImplementedError(f"scheduling policy {model.scheduling_policy!r}")
    if model.route_model != "flat" or hw.G != 1:
        raise NotImplementedError("this is the v1.1 scheduler (one zone, flat trips); the tiled chip "
                                  "(G > 1) needs route_model: routed, which runs tiled.schedule_tiled")
    ops = lc.ops
    k = model.k
    ion = ions_per_patch(d)
    S = hw.S

    # ---- feasibility before simulating -----------------------------------------------
    kinds = Counter(op.kind for op in ops)
    if (kinds["CNOT"] or kinds["T"] or kinds["S"]) and 2 * ion > S:
        return ScheduleResult(False, f"zone too small for two patches: {S:g} ions, d={d}")
    if kinds["T"] and F_T == 0:
        return ScheduleResult(False, "T gates present but no magic-state supply")
    if (kinds["T"] or kinds["S"]) and F_Y == 0:
        return ScheduleResult(False, "S gates or T corrections present but no Y-state supply")
    des_T = factory.design(d) if F_T else None
    des_Y = y_supply.design(d) if F_Y else None
    if any(max_patch_ions(des) > S for des in (des_T, des_Y) if des is not None):
        return ScheduleResult(False, "a factory patch does not fit in the zone")
    t_reaction = decoder.t_reaction(d, k)
    if rng is None:
        rng = random.Random(model.base_seed)
    random_T = model.factory_output == "random"
    fast_forward = skip_idle and not record_trace
    ids = Ids()
    sup_T = (Supply(des_T, F_T, "T", rng if random_T else None, ids, jit=model.just_in_time,
                    cap=model.max_stock_T) if F_T else None)
    sup_Y = (Supply(des_Y, F_Y, "Y", None, ids, jit=model.just_in_time, cap=model.max_stock_Y)
             if F_Y else None)
    supplies = [sp for sp in (sup_T, sup_Y) if sp is not None]
    stock_T = sup_T.stock if sup_T else []
    stock_Y = sup_Y.stock if sup_Y else []
    L_T = math.ceil(des_T.lead) if des_T else 0
    L_Y = math.ceil(des_Y.lead) if des_Y else 0

    # ---- state ------------------------------------------------------------------------
    chain: dict[int, list[int]] = defaultdict(list)
    for op in ops:
        for p in op.patches:
            chain[p].append(op.id)
    demand = Demand(ops, chain)
    ptr = {p: 0 for p in chain}
    cand: set[int] = {c[0] for c in chain.values()}    # each patch's next operation
    prio = _priorities(ops, k)
    done = [False] * len(ops)
    op_sweep = [-1] * len(ops)
    op_end = [0.0] * len(ops)
    op_tsweep = [0.0] * len(ops)                  # duration of the sweep each operation ran in
    waits: list[Counter] = [Counter() for _ in ops]
    live: set[int] = set()
    pending: dict[int, list[Correction]] = {}     # patches with corrections still open
    t_counter = 0
    n_done = 0
    time = 0.0
    sweep = 0
    P_tot = P_act = P_T = P_Y = 0.0
    pe_sum = 0.0                                  # Σ p_eff over data patch-rounds
    n_rounds = 0
    n_T = n_S = n_Sc = 0
    peak_ions, peak_break = 0, {}
    prof = QubitProfile()
    zone_peak = 0
    min_ts, max_ts = math.inf, -math.inf
    agg = {key: RunningSum() for key in
           ("live_patches", "zone_fill", "T_consumed_per_sweep", "Y_consumed_per_sweep", "t_sweep")}
    sweeps: list[SweepRecord] = []
    visits: list[VisitRecord] = []
    prev_visit: frozenset | None = None           # zone contents of the last visit (decision 34)
    last_end: dict[tuple, float] = {}             # when each live patch's last round ended (decision 35)
    transport = 0.0
    stall = 0
    stall_limit = int(20 * (L_T + L_Y + k + 10))
    iv = RoundInterval(model, hw, d)              # decision 71: tuned round interval (off: every sweep)
    stale: set[int] = set()                       # data patches that skipped the last sweep (71d)

    # Labels: (key, trace name). The key is the patch's identity for zone residency (decision 34) and
    # for its idle clock (decision 35): a data patch, a state (by its number), a factory patch.
    dlab = {p: (("D", p), f"D{p}") for p in chain}
    helper_kinds = set(HELPER)
    es = ErasureScale(hw, model)                  # v1.7: erasure factor in A per distance (1 without)
    A, p2q, T2 = es.A_of(d), hw.p_2q, hw.T2
    pth0 = hw.p_th
    pth1 = p_th_eff(hw.p_th, model.alpha_th, 1)
    pA0 = p_logical(p2q, d, A, pth0)
    pA1 = p_logical(p2q, d, A, pth1)
    t_load_cache: dict[int, float] = {}
    layer_cache: dict[tuple, float] = {}

    def t_load(n: int) -> float:
        v = t_load_cache.get(n)
        if v is None:
            v = t_load_cache[n] = hw.t_load(d, n)
        return v

    def layer_time(key: tuple, n: int) -> float:
        """gate_time (zone residency) or visit_time (without), for layer key (2q, 1q, readout)."""
        ck = key if model.zone_residency else key + (n,)
        v = layer_cache.get(ck)
        if v is None:
            kw = dict(extra_2q_layers=key[0], extra_1q_layers=key[1], helper_readout=key[2])
            v = layer_cache[ck] = (hw.gate_time(**kw) if model.zone_residency
                                   else hw.visit_time(d, n, **kw))
        return v

    def next_op(p: int) -> int | None:
        c = chain[p]
        return c[ptr[p]] if ptr[p] < len(c) else None

    def record(n_live: int, zone_fill: float, tT: int, tY: int, t_sweep: float) -> None:
        nonlocal min_ts, max_ts
        agg["live_patches"].add(n_live)
        agg["zone_fill"].add(zone_fill)
        agg["T_consumed_per_sweep"].add(tT)
        agg["Y_consumed_per_sweep"].add(tY)
        agg["t_sweep"].add(t_sweep)
        min_ts = min(min_ts, t_sweep)
        max_ts = max(max_ts, t_sweep)

    def place_orders() -> None:
        if sup_T:
            sup_T.order(demand.count("T", ptr, L_T))
        if sup_Y:
            sup_Y.order(y_demand(demand, ptr, L_Y, pending, model.s_correction_policy))

    place_orders()                                # what the first operations will need

    while n_done < len(ops):
        if sweep >= max_sweeps:
            return ScheduleResult(False, "sweep limit reached")
        if error_limit is not None and P_tot + P_T + P_Y > error_limit + 1e-12:
            # decision 66: the total never falls, so this point is already over budget
            return ScheduleResult(False, f"error over budget: stopped at sweep {sweep}, P_mem {P_tot:.2e} + "
                                  f"P_T {P_T:.2e} + P_Y {P_Y:.2e} > {error_limit:.2e}", runtime=time,
                                  n_sweeps=sweep, P_mem=P_tot, P_T=P_T, P_Y=P_Y)
        t_s = time
        prev_at_start = prev_visit
        corrs_at_start = [c for cs in pending.values() for c in cs] if fast_forward else []

        # ---- 1. ready operations and S-correction candidates ---------------------------
        cause: dict[int, str] = {}
        ready: list[tuple[float, int, str, int]] = []      # (priority, tiebreak, kind, id/patch)
        scorr_for: dict[int, int] = {}                      # patch -> blocked op id
        for oid in cand:
            op = ops[oid]
            if any(next_op(p) != oid for p in op.patches):
                continue                                     # waits for another patch's chain
            blocked = False
            for p in op.patches:
                if not blocks_on(op, p):
                    continue
                for corr in pending.get(p, ()):
                    if not corr.resolved(t_s):
                        blocked = True
                        cause.setdefault(oid, "reaction")
                    elif corr.needs_S and not corr.s_done:
                        blocked = True
                        scorr_for.setdefault(p, oid)
            if not blocked:
                ready.append((prio[oid], -oid, "op", oid))
        for p, oid in scorr_for.items():
            ready.append((prio[oid] + 1.0, -oid, "scorr", p))
        ready.sort(reverse=True)

        # ---- 2-3. select operations; a gadget takes the oldest state in stock --------------
        used: set[int] = set()
        stock = {"T": stock_T, "Y": stock_Y}
        taken = {"T": 0, "Y": 0}
        groups: list[dict] = []
        for _, _, what, x in ready:
            if what == "scorr":
                p, blocked_op = x, scorr_for[x]
                if p in used:
                    cause.setdefault(blocked_op, "zone")
                    continue
                if taken["Y"] >= len(stock_Y):
                    cause.setdefault(blocked_op, "factory")
                    continue
                st = stock_Y[taken["Y"]]
                taken["Y"] += 1
                used.add(p)
                groups.append({"kind": "S_CORR", "patches": (p,), "op": None, "helper": "Y", "state": st})
                cause.setdefault(blocked_op, "reaction")
                continue
            op = ops[x]
            if any(p in used for p in op.patches):
                cause.setdefault(x, "zone")
                continue
            h = HELPER.get(op.kind)
            st = None
            if h and taken[h] >= len(stock[h]):
                cause.setdefault(x, "factory")
                continue
            if iv.refresh and any(p in stale for p in op.patches):
                # 71d: a patch that skipped the last sweep gets a round first; the gate goes next sweep.
                # Checked once the gate could otherwise run, so a patch waiting for a state keeps skipping.
                cause.setdefault(x, "refresh")
                iv.refresh_waits += 1
                continue
            if h:
                st = stock[h][taken[h]]
                taken[h] += 1
            used.update(op.patches)
            groups.append({"kind": op.kind, "patches": op.patches, "op": x, "helper": h, "state": st})
        # every op that was dep-ready but not executed has a cause recorded
        executed_ids = {g["op"] for g in groups if g["op"] is not None}
        for oid in cand:
            if oid not in executed_ids and all(next_op(p) == oid for p in ops[oid].patches):
                cause.setdefault(oid, "zone")

        # ---- 4. pack live patches into visits -------------------------------------------
        taken_T, taken_Y = taken["T"], taken["Y"]
        group_items: list[list[tuple[int, tuple]]] = []
        in_group: set[int] = set()
        sink: dict[tuple, tuple] = {}              # helper and factory patches: key -> (accumulator, weight, distance)
        cnot_keys: set[tuple] = set()              # patches whose round follows a transversal CNOT
        ions_stock = ions_y = ions_factory = 0
        for g in groups:
            items = [(ion, dlab[p]) for p in g["patches"]]
            st = g["state"]
            if st is not None:
                key = (g["helper"], st.sid)
                items.append((ion, (key, g["helper"])))
                sink[key] = (st, 1.0, d)
                ions_stock += ion
            if g["kind"] in TWO_PATCH_KINDS:
                cnot_keys.update(lab[0] for _, lab in items)
            group_items.append(items)
            in_group.update(g["patches"])
        n_data_groups = len(group_items)
        data_now = live | {g["patches"][0] for g in groups if g["kind"] == "INIT"}
        skipped: list[tuple] = []                  # 71c: patches with no round this sweep, (ions, label)
        eligible: list[tuple] = []                 # keys that may skip and get a round this sweep
        stock_keys: set[tuple] = set()             # stored states charged by the table (data_and_stock)
        if iv.on:
            # patches that keep their round: a ready gate waiting for zone room or for its refresh
            keep_round = {p for oid, c in cause.items() if c in ("zone", "refresh") for p in ops[oid].patches}
            singles = []
            for p in sorted(data_now - in_group):
                lab = dlab[p]
                if p in live and p not in pending and p not in keep_round:
                    le = last_end.get(lab[0])
                    if le is not None and iv.skips(t_s - le):
                        skipped.append((ion, lab))
                        continue
                    eligible.append(lab[0])
                singles.append((ion, lab))
        else:
            singles = [(ion, dlab[p]) for p in sorted(data_now - in_group)]
        for h, name, stk, n0 in (("T", "Tstock", stock_T, taken_T), ("Y", "Ystock", stock_Y, taken_Y)):
            for st in stk[n0:]:
                key = (h, st.sid)
                ions_stock += ion
                if iv.stock:
                    stock_keys.add(key)
                    le = last_end.get(key)
                    if le is not None and iv.skips(t_s - le):
                        skipped.append((ion, (key, name)))
                        continue
                    eligible.append(key)
                singles.append((ion, (key, name)))
                sink[key] = (st, 1.0, d)
        if iv.stock:
            stock_keys.update((g["helper"], g["state"].sid) for g in groups if g["state"] is not None)
        fgroups: list[list] = []
        fsingles: list = []
        for sp in supplies:
            sp.items(fgroups, fsingles)
        for x, key, name, dist, acc, w in fsingles:
            singles.append((x, (key, name)))
            sink[key] = (acc, w, dist)
            if name == "Yprep":
                ions_y += x                           # a Y-preparation unit at work
            elif name in HELPER_NAMES:
                ions_stock += x                       # a finished state held by its unit
            else:
                ions_factory += x
        for grp in fgroups:
            group_items.append([(x, (key, name)) for x, key, name, _, _, _ in grp])
            for x, key, name, dist, acc, w in grp:
                sink[key] = (acc, w, dist)
                ions_factory += x
                cnot_keys.add(key)                    # a factory CNOT lowers the threshold like any other
        # a skipping patch is still on the chip (it counts for trip lengths), only not in a visit
        n_live_patches = sum(len(it) for it in group_items) + len(singles) + len(skipped)
        bins = _pack(group_items, singles, S)
        saved_now = 0
        if skipped:                                 # 71k: visits that packing every patch would need, minus these
            saved_now = len(_pack(group_items, singles + skipped, S)) - len(bins)
            iv.visits_saved += saved_now
            iv.rounds_skipped += len(skipped)

        durations = []
        moves = []                                     # transport per visit, in order
        for bi, (ions_used, gidx, labels) in enumerate(bins):
            gk = {groups[i]["kind"] if i < n_data_groups else "FCNOT" for i in gidx}
            key = (1 if (gk & TWO_PATCH_KINDS or "FCNOT" in gk) else 0, 1 if gk & ONE_Q_LAYER_KINDS else 0,
                   bool(gk & helper_kinds))
            if model.zone_residency:
                # Decision 34: a visit holding exactly the previous visit's patches needs no trip; one
                # loading nothing new needs no post-transport cooling. (Transport is one lump per visit
                # in this flat model, so any change of contents pays the whole round trip.)
                cur = frozenset(lab[0] for lab in labels)
                same = prev_visit is not None and cur == prev_visit
                loads = prev_visit is None or not cur <= prev_visit
                t_move = 0.0 if same else t_load(n_live_patches)
                dur = t_move + layer_time(key, n_live_patches) - (0.0 if loads else hw.t_cool)
                transport += t_move
                moves.append(t_move)
                prev_visit = cur
            else:
                dur = layer_time(key, n_live_patches)
                t_move = t_load(n_live_patches)
                transport += t_move
                moves.append(t_move)
            durations.append(dur)
            if ions_used > zone_peak:
                zone_peak = int(ions_used)
            if record_trace:
                visits.append(VisitRecord(
                    sweep, bi, t_s + sum(durations[:-1]), dur, int(ions_used), [lab[1] for lab in labels],
                    [groups[i]["kind"] + "(" + ",".join(f"D{p}" for p in groups[i]["patches"]) + ")"
                     for i in gidx if i < n_data_groups]))
        t_sweep = sum(durations)
        if not bins and skipped:
            # 71g: every patch skips and nothing else is live: no visits; time moves to the first due round
            t_sweep = min(last_end[lab[0]] for _, lab in skipped) + iv.tau - t_s

        # ---- 5a. this sweep's rounds: each patch at its own p_eff (decision 35) ----------------
        # (simulated + tuned, decision 71e: p_L at p_2q times the table's ratio for the patch's gap)
        ends: dict[tuple, float] = {}
        t_cur = t_s
        pe_sweep = 0.0
        n_data_rounds = 0
        for (_, _, labels), dur in zip(bins, durations):
            for key, _ in labels:
                idle = t_cur - last_end.get(key, t_cur)
                pe = p2q + (idle / T2 if idle > 0.0 else 0.0)
                cn = key in cnot_keys
                if key[0] == "D":
                    if iv.simulated:
                        P_tot += (pA1 if cn else pA0) * iv.ratio(idle)
                    else:
                        P_tot += p_logical(pe, d, A, pth1 if cn else pth0)
                    P_act += pA1 if cn else pA0
                    pe_sweep += pe
                    n_data_rounds += 1
                else:
                    acc, w, dist = sink[key]
                    if w:
                        if iv.simulated and key in stock_keys:
                            acc.e += w * (pA1 if cn else pA0) * iv.ratio(idle)
                        else:
                            acc.e += w * patch_error(pe, dist, es.A_of(dist), pth1 if cn else pth0, p2q)
                ends[key] = t_cur + dur
            t_cur += dur
        for _, lab in skipped:                         # a skipping patch keeps its clock (71c)
            ends[lab[0]] = last_end[lab[0]]
        last_end = ends
        stale = {lab[0][1] for _, lab in skipped if lab[0][0] == "D"}
        pe_sum += pe_sweep
        n_rounds += n_data_rounds
        for g in groups:                              # a consumed state's error is booked now (decision 36)
            if g["state"] is not None:
                if g["helper"] == "T":
                    P_T += g["state"].e
                else:
                    P_Y += g["state"].e

        # ---- 5b. complete operations ------------------------------------------------------
        time_end = t_s + t_sweep
        for g in groups:
            if g["kind"] == "S_CORR":
                p = g["patches"][0]
                for corr in pending.get(p, ()):
                    if corr.needs_S and not corr.s_done and corr.resolved(t_s):
                        corr.s_done = True
                        break
                n_Sc += 1
                continue
            oid = g["op"]
            op = ops[oid]
            done[oid] = True
            n_done += 1
            op_sweep[oid] = sweep
            op_end[oid] = time_end
            op_tsweep[oid] = t_sweep
            for p in op.patches:
                ptr[p] += 1
            cand.discard(oid)
            for p in op.patches:
                nxt = next_op(p)
                if nxt is not None:
                    cand.add(nxt)
            if op.kind == "INIT":
                live.add(op.patches[0])
            elif op.kind in ("MEAS_Z", "MEAS_X"):
                live.discard(op.patches[0])
                pending.pop(op.patches[0], None)
            elif op.kind == "S":
                n_S += 1
            elif op.kind == "T":
                n_T += 1
                t_counter += 1
                p = op.patches[0]
                policy = model.s_correction_policy
                if policy == "always":
                    needs = True
                elif policy == "random":
                    needs = rng.random() < 0.5
                else:
                    needs = t_counter % 2 == 1
                if needs:
                    for corr in pending.get(p, ()):
                        if corr.needs_S and not corr.s_done:
                            corr.needs_S = False      # S·S = Z, a Pauli: goes to the frame
                            needs = False
                            break
                pending.setdefault(p, []).append(Correction(oid, sweep + k - 1, needs))
        del stock_T[:taken_T]
        del stock_Y[:taken_Y]

        close_windows(pending, sweep, time_end, t_reaction)

        for oid, c in cause.items():
            if not done[oid]:
                waits[oid][c] += t_sweep

        # ---- 5c. supply: one round per sweep for every working unit; new orders ---------------
        versions = [sp.version for sp in supplies]
        for sp in supplies:
            sp.step()
        if any(sp.hopeless for sp in supplies):
            return ScheduleResult(False, "factory check cannot pass (inputs too poor)")
        place_orders()
        supply_quiet = versions == [sp.version for sp in supplies]
        for sp in supplies:                           # a finished state is its factory's patch, renamed
            for new, old in sp.births:
                if old in last_end:
                    last_end[new] = last_end[old]
                if prev_visit is not None and old in prev_visit:
                    prev_visit = (prev_visit - {old}) | {new}
            sp.births.clear()

        # ---- 5d. records ----------------------------------------------------------------------
        ions_data = ion * len(data_now)
        total_ions = ions_data + ions_factory + ions_y + ions_stock
        if total_ions > peak_ions:
            peak_ions = total_ions
            peak_break = {"data": ions_data, "factory": ions_factory, "y_units": ions_y, "stock": ions_stock}
        executed_now = sum(1 for g in groups if g["op"] is not None)
        zone_fill = (sum(b[0] for b in bins) / len(bins)) / S if bins else 0.0
        if record_trace:
            sweeps.append(SweepRecord(
                sweep, t_s, t_sweep, len(bins), n_live_patches, int(sum(b[0] for b in bins)), zone_fill,
                taken_T, taken_Y, len(stock_T), len(stock_Y), executed_now,
                pe_sweep / n_data_rounds if n_data_rounds else p2q))
        prof.add(t_sweep, ions_data, ions_factory, ions_y, ions_stock)
        record(n_live_patches, zone_fill, taken_T, taken_Y, t_sweep)
        stall = 0 if executed_now or any(g["kind"] == "S_CORR" for g in groups) else stall + 1
        if stall > stall_limit:
            return ScheduleResult(False, "schedule stalled (no progress)")
        time = time_end
        sweep += 1

        # ---- fast-forward over sweeps that repeat this one --------------------------------------
        # An idle sweep (nothing ran) in which no factory reached anything and the zone ended as it
        # began is repeated, visit for visit, until a decoder window resolves (which can make an
        # operation ready) or a factory reaches the end of a phase. In a repeat every patch has waited
        # the rest of the sweep since its last round, so each repeat adds the same errors.
        if not (fast_forward and not groups and supply_quiet
                and (not model.zone_residency or prev_visit == prev_at_start)):
            continue
        quiet = min((sp.quiet_rounds() for sp in supplies), default=math.inf)
        if quiet < 1:
            continue
        if iv.on:
            # 71g: a repeat must hold the same patches in its visits. Every patch that may skip and got a
            # round must be due again by the next sweep, no gate may be waiting for its refresh, and the
            # jump stops where a skipping patch becomes due. A sweep with no visits is never repeated.
            if not bins or "refresh" in cause.values() or iv.due_before_next([time_end - last_end[k] for k in eligible]):
                continue
            quiet = min(quiet, iv.repeats_while_skipping([time_end - last_end[lab[0]] for _, lab in skipped],
                                                         t_sweep))
            if quiet < 1:
                continue
        # corrections open when this sweep began, including any pruned at its end (resolved by now)
        open_corrs = [c for c in corrs_at_start if not c.resolved(t_s)]
        waiting = [(oid, c) for oid, c in cause.items() if not done[oid]]
        dP = dA = dpe = 0.0
        n_past = 0                                      # rounds per repeat charged past the table (71i)
        incs: list[tuple] = []
        for (_, _, labels), dur in zip(bins, durations):
            gap = t_sweep - dur
            pe = p2q + gap / T2
            if iv.simulated:
                rr, past = iv.curve.ratio(gap)
                pL_data = pA0 * rr
            else:
                rr, past = 1.0, False
                pL_data = p_logical(pe, d, A, pth0)
            for key, _ in labels:
                if key[0] == "D":
                    dP += pL_data
                    dA += pA0
                    dpe += pe
                    n_past += past
                else:
                    acc, w, dist = sink[key]
                    if w:
                        if iv.simulated and key in stock_keys:
                            incs.append((acc, w * pA0 * rr))
                            n_past += past
                        else:
                            incs.append((acc, w * patch_error(pe, dist, es.A_of(dist), pth0, p2q)))
        ends = {}
        while quiet >= 1:
            if sweep >= max_sweeps:
                return ScheduleResult(False, "sweep limit reached")
            if error_limit is not None and P_tot + P_T + P_Y > error_limit + 1e-12:
                # decision 66: the total never falls, so this point is already over budget
                return ScheduleResult(False, f"error over budget: stopped at sweep {sweep}, P_mem {P_tot:.2e} + "
                                      f"P_T {P_T:.2e} + P_Y {P_Y:.2e} > {error_limit:.2e}", runtime=time,
                                      n_sweeps=sweep, P_mem=P_tot, P_T=P_T, P_Y=P_Y)
            t_s = time
            if any(c.resolved(t_s) for c in open_corrs):
                break                                   # build this sweep: something may be ready
            quiet -= 1
            for t_move in moves:
                transport += t_move
            P_tot += dP
            P_act += dA
            pe_sum += dpe
            n_rounds += n_data_rounds
            if iv.on:
                iv.past_table += n_past
                iv.rounds_skipped += len(skipped)
                iv.visits_saved += saved_now
            for acc, inc in incs:
                acc.e += inc
            time_end = t_s + t_sweep
            if pending:
                close_windows(pending, sweep, time_end, t_reaction)
            for oid, c in waiting:
                waits[oid][c] += t_sweep
            for sp in supplies:
                sp.advance_quiet()
            prof.add(t_sweep, ions_data, ions_factory, ions_y, ions_stock)
            record(n_live_patches, zone_fill, 0, 0, t_sweep)
            stall += 1
            if stall > stall_limit:
                return ScheduleResult(False, "schedule stalled (no progress)")
            time = time_end
            sweep += 1
        # the idle clocks, as the last repeated sweep left them
        t_cur = time - t_sweep
        for (_, _, labels), dur in zip(bins, durations):
            for key, _ in labels:
                ends[key] = t_cur + dur
            t_cur += dur
        for _, lab in skipped:
            ends[lab[0]] = last_end[lab[0]]
        last_end = ends

    # ---- results -----------------------------------------------------------------------------
    runtime = time
    shares = Counter()
    cur = max(range(len(ops)), key=lambda i: (op_end[i], i)) if ops else None
    while cur is not None:
        shares.update(waits[cur])
        shares["zone"] += op_tsweep[cur]                      # the op's own sweep
        deps = ops[cur].deps
        cur = max(deps, key=lambda i: (op_end[i], i)) if deps else None
    total = sum(shares.values()) or 1.0
    causes = ("zone", "factory", "reaction") + (("refresh",) if iv.on else ())
    bottleneck = {c: shares.get(c, 0.0) / total for c in causes}

    n_Y_used = n_S + n_Sc
    T_rounds = None
    if random_T and n_T:
        made_T = sorted(sup_T.made())
        T_rounds = made_T[n_T - 1] if len(made_T) >= n_T else math.inf
    lb = _lower_bounds(ops, hw, d, n_T, n_Y_used, F_T, F_Y, des_T.cycle if des_T else math.inf,
                       des_Y.cycle if des_Y else math.inf, t_reaction, T_rounds,
                       t_min=(hw.gate_time() - hw.t_cool) if model.zone_residency else None)

    return ScheduleResult(
        feasible=True,
        runtime=runtime,
        n_sweeps=sweep,
        peak_ions=peak_ions,
        peak_breakdown=peak_break,
        avg_ions=prof.average(),
        qubit_profile=prof.samples(),
        P_mem=P_tot,
        P_mem_idle=P_tot - P_act,
        P_mem_active=P_act,
        P_T=P_T,
        P_Y=P_Y,
        factory_design=des_T.name if des_T else "",
        zone_peak_ions=zone_peak,
        mean_p_eff=pe_sum / n_rounds if n_rounds else hw.p_2q,
        n_T=n_T,
        n_S_gates=n_S,
        n_S_corrections=n_Sc,
        min_t_sweep=min_ts if sweep else 0.0,
        max_t_sweep=max_ts if sweep else 0.0,
        t_reaction=t_reaction,
        decoder_throughput_ok=decoder.throughput_ok(d, min_ts),
        lower_bound=lb,
        bottleneck_shares=bottleneck,
        profile_summary={key: a.summary() for key, a in agg.items()},
        transport_time=transport,
        layout={"G": 1, "data_tiles": 1, "factory_tiles": 0,
                "zone_side_slots": math.isqrt(max(1, int(S // ion)) - 1) + 1,
                "slots_per_tile": int(agg["live_patches"].peak or 1),
                "reserved_slots": (F_T * des_T.max_patches if des_T else 0) + (F_Y * des_Y.max_patches if des_Y else 0)},
        interval=iv.summary(n_rounds),
        sweeps=sweeps,
        visits=visits,
    )
