"""The v1.2 scheduler: the sweep scheduler on the tiled chip (design decisions 27-33; docs/scheduler.md).

Everything the v1.1 scheduler decides about operations is unchanged: readiness, critical-path priority,
at most one operation per patch per sweep, S corrections, decoder windows, factories as phases with
just-in-time production, random draws, error accounting (per-patch idle time, each helper state's
running error booked when it is consumed). What changes is where patches are and how a sweep is timed.

- **Chip** (decision 27, ``layout.py``): ``G`` tiles, each a zone of ``S`` ions (``z × z`` slots) with
  rings of shelf slots. ``G = max`` uses enough data tiles that each tile's patches fit in one visit.
- **Placement** (decision 28, ``placement.py``): balanced greedy placement of patches on data tiles;
  helpers take the slots nearest the zone.
- **Helpers** (decision 30): ``per_tile``: every data tile has ``F_T`` factories with their magic-state
  stock and ``F_Y`` Y-preparation units with their Y stock; ``factory_tiles``: the ``factory_tiles``
  central tiles hold ``F_T`` factories each and their stock, and deliver finished states to data tiles
  (available from the next sweep; their corridor crossings count in that sweep's first move phase).
  Factory and Y-preparation patches keep reserved slots next to the zone; a stored state takes a free
  slot when it is made (or delivered) and releases it when it is consumed (decisions 36, 47), and a
  finished state with no free slot stays in its factory.
- **CNOT between tiles** (decision 29): one patch travels to the other's zone, joins that tile's visit,
  then stays there or returns (balance limit).
- **Lockstep** (decision 32): each tile packs its own patches into visits; a sweep is ``max`` visits
  cycles; every cycle is an unload phase, a load phase (all tiles together) and a gate period (the
  slowest tile). A move phase lasts as long as its longest route or its busiest zone entry or tile
  border (``layout.phase_time``). The run ends with a final unload, as each v1.1 visit includes one.
- **Round interval** (decision 71, ``intervals.py``): as in ``scheduler.schedule``. A data patch about to
  move to another tile keeps its round. Each tile's skipped visits are counted against packing every
  patch (cycles saved per tile), and every run counts the cycles each tile waits for the busiest one.
"""

from __future__ import annotations

import bisect
import math
import random
from collections import Counter, defaultdict

from .config import ModelConfig
from .decoder import DecoderModel
from .factories import (Demand, FactoryChoice, Ids, State, Supply, YStateSupply, max_patch_ions,
                        patch_error)
from .hardware import HardwareModel
from .erasure import ErasureScale
from .intervals import RoundInterval
from .layout import Slot, chip_for, queue_time, route_time
from .lowering import LogicalOp, LoweredCircuit
from .placement import cnot_pairs, greedy_placement, may_stay, rebalance, traveller
from .qec import ions_per_patch, p_logical, p_th_eff
from .scheduler import (HELPER, ONE_Q_LAYER_KINDS, TWO_PATCH_KINDS, Correction, QubitProfile, RunningSum,
                        ScheduleResult, SweepRecord, VisitRecord, _lower_bounds, _pack, _priorities,
                        blocks_on, close_windows)

HELPER_NAMES = {"T", "Y", "Tstock", "Ystock", "Yprep"}     # trace names counted as helper qubits


def key_label(key: tuple) -> str:
    """A unique string for a patch key from factories.py, e.g. ("F", (2, "T", 0), 5) -> "F2.T.0.5"."""
    out: list[str] = []

    def flat(x) -> None:
        if isinstance(x, tuple):
            for y in x:
                flat(y)
        else:
            out.append(str(x))

    flat(key[1:])
    return key[0] + ".".join(out)


def peak_live_data(ops: list[LogicalOp]) -> int:
    live: set[int] = set()
    peak = 0
    for op in ops:
        if op.kind == "INIT":
            live.add(op.patches[0])
            peak = max(peak, len(live))
        elif op.kind in ("MEAS_Z", "MEAS_X"):
            live.discard(op.patches[0])
    return peak


def schedule_tiled(lc: LoweredCircuit, hw: HardwareModel, model: ModelConfig, d: int, F_T: int,
                   F_Y: int, factory: FactoryChoice, y_supply: YStateSupply, decoder: DecoderModel,
                   record_trace: bool = False, max_sweeps: int = 2_000_000,
                   rng: random.Random | None = None, factory_tiles: int = 0,
                   skip_idle: bool = True, F_T_total: int | None = None,
                   error_limit: float | None = None) -> ScheduleResult:
    """``error_limit`` (decision 66): stop, as rejected, once P_mem + P_T + P_Y passes it.

    ``F_T_total`` (decision 57): the chip's total number of T factories, spread evenly over the tiles
    that hold factories (data tiles when distributed, the factory tiles when centralized; some tiles
    get one more when it does not divide); ``F_T`` is then ignored. Without it, ``F_T`` counts per tile.

    ``skip_idle``: as in ``scheduler.schedule``, sweeps that repeat an idle sweep (nothing ran, nothing
    happened in any factory, nothing was delivered, no patch relocated, every zone ended as it began)
    are accounted for without being rebuilt; the results agree to rounding."""
    if model.rounds_per_cnot != 1 or model.n_buf != 1:
        raise NotImplementedError("v1 implements rounds_per_cnot = 1 and n_buf = 1 only")
    if model.scheduling_policy != "critical_path":
        raise NotImplementedError(f"scheduling policy {model.scheduling_policy!r}")
    ops = lc.ops
    k = model.k
    ion = ions_per_patch(d)
    S = hw.S
    if F_T_total is not None:
        F_T = int(F_T_total)

    # ---- feasibility before simulating (as v1.1) -------------------------------------------------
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
    jit = model.just_in_time
    L_T = math.ceil(des_T.lead) if des_T else 0
    L_Y = math.ceil(des_Y.lead) if des_Y else 0
    n_fT = des_T.max_patches if des_T else 0          # slots one factory unit may need at once
    n_fY = des_Y.max_patches if des_Y else 0
    # patches a factory typically has live (its first phase, plus its lower units): for G = max
    typ_T = (len(des_T.phases[0].patch_ions) + des_T.k) if des_T else 0

    # ---- the chip ---------------------------------------------------------------------------------
    per_tile = model.helper_placement == "per_tile"
    n_ft = 0 if (per_tile or not F_T) else int(factory_tiles)
    ppz = max(1, int(S // ion))                       # patches one visit holds
    z = math.isqrt(ppz - 1) + 1                       # ceil(sqrt(ppz))
    cap_T, cap_Y = model.max_stock_T, model.max_stock_Y
    patches = sorted({p for op in ops for p in op.patches})
    pairs = cnot_pairs(ops, 0, model.placement_window)
    total_T = F_T if F_T_total is not None else None
    if total_T and n_ft and total_T < n_ft:
        return ScheduleResult(False, f"fewer factories than factory tiles: {total_T} < {n_ft}")
    # f: factories in the fullest tile that holds any. With a total, it depends on how many tiles
    # hold factories, which (distributed) the placement decides: settle it by repetition.
    f = math.ceil(total_T / n_ft) if (total_T and n_ft) else F_T
    f_built = None
    for _ in range(6):
        f_built = f
        # reserved slots (factory and Y-preparation patches) plus headroom for stock, which takes free slots
        helpers_data = ((f * n_fT if per_tile else 0) + (cap_T if F_T else 0)
                        + F_Y * n_fY + (cap_Y if F_Y else 0))
        helpers_factory = f * n_fT + cap_T if n_ft else 0
        # helpers usually live in a data tile (stock comes and goes): factories (per tile) and Y prep
        helpers_live = (f * typ_T if per_tile else 0) + F_Y * n_fY
        one_visit = max(1, ppz - helpers_live)        # data patches one visit holds beside them
        if hw.G == "max":
            n_data = max(1, math.ceil(max(1, peak_live_data(ops)) / one_visit))
        else:
            n_data = int(hw.G) - n_ft
            if n_data < 1:
                return ScheduleResult(False, f"no data tile left: G = {hw.G}, factory tiles = {n_ft}")
        G = n_data + n_ft
        per_data_tile = max(math.ceil(len(patches) / n_data), one_visit)
        chip = chip_for(G, z, max(helpers_data + per_data_tile + 2, helpers_factory), n_ft)
        all_data_tiles = [t for t in range(G) if t not in chip.factory_tiles]
        tiles = list(range(G))
        serve = greedy_placement(patches, all_data_tiles, pairs, one_visit=one_visit)
        # tiles the placement leaves without data stay idle: no factories or Y preparation there
        data_tiles = [t for t in all_data_tiles if t in set(serve.values())]
        fac_tiles = list(chip.factory_tiles) if n_ft else (list(data_tiles) if F_T else [])
        if not total_T or n_ft:
            break
        if total_T < len(fac_tiles):
            return ScheduleResult(False, f"fewer factories than data tiles (distributed): "
                                         f"{total_T} < {len(fac_tiles)}")
        f_new = math.ceil(total_T / len(fac_tiles))
        if f_new == f:
            break
        f = f_new
    # factories per tile
    if total_T:
        base, extra = divmod(total_T, len(fac_tiles))
        fT = {t: base + (1 if i < extra else 0) for i, t in enumerate(fac_tiles)}
        if max(fT.values(), default=0) > f_built:
            return ScheduleResult(False, "factory spread did not settle")
    else:
        fT = {t: F_T for t in fac_tiles}

    free: dict[int, list[Slot]] = {t: list(chip.slots[t]) for t in tiles}
    slot_key = lambda s: (s.m, s.y, s.x)                                   # noqa: E731

    def take(t: int) -> Slot | None:
        return free[t].pop(0) if free[t] else None

    def give_back(s: Slot) -> None:
        bisect.insort(free[s.tile], s, key=slot_key)

    # Factory and Y-preparation patches keep reserved slots next to the zone; which patch of a unit
    # sits in which of them is settled as phases come and go (``fslot``).
    pool: dict[int, list[Slot]] = {t: [] for t in tiles}
    for t in tiles:
        n_res = fT.get(t, 0) * n_fT + (F_Y * n_fY if t in data_tiles else 0)
        for _ in range(n_res):
            sl = take(t)
            if sl is not None:
                pool[t].append(sl)
    fslot: dict[str, Slot] = {}

    weight: Counter = Counter()
    for (a, b), n in pairs.items():
        weight[a] += n
        weight[b] += n
    loc: dict[int, Slot] = {}
    for p in sorted(patches, key=lambda p: (-weight[p], p)):
        loc[p] = take(serve[p])
        if loc[p] is None:
            return ScheduleResult(False, "no free slot for a data patch in its tile")

    # ---- state (as v1.1, with supply per tile) ----------------------------------------------------
    chain: dict[int, list[int]] = defaultdict(list)
    for op in ops:
        for p in op.patches:
            chain[p].append(op.id)
    ptr = {p: 0 for p in chain}
    cand: set[int] = {c[0] for c in chain.values()}    # each patch's next operation
    prio = _priorities(ops, k)
    done = [False] * len(ops)
    op_sweep = [-1] * len(ops)
    op_end = [0.0] * len(ops)
    op_tsweep = [0.0] * len(ops)                # duration of the sweep each operation ran in
    waits: list[Counter] = [Counter() for _ in ops]
    live: set[int] = set()
    pending: dict[int, list[Correction]] = {}   # patches with corrections still open
    ids = Ids()

    def make_supply(des, n_units: int, kind: str, t: int, cap: int, draw_rng) -> Supply:
        sp = Supply(des, n_units, kind, draw_rng, ids, uid=(t,), jit=jit, cap=cap)

        def admit(st: State) -> bool:
            """A finished state enters the stock if a slot near the zone is free (decision 36) and the
            stock is below its limit (``max_stock``, a design choice in the model file, not scanned):
            without the limit, states made ahead of use fill every free slot."""
            if len(sp.stock) >= cap:
                return False
            sl = take(t)
            if sl is None:
                return False
            st.slot = sl
            return True

        sp.admit = admit
        return sp

    supT = {t: make_supply(des_T, fT[t], "T", t, cap_T, rng if random_T else None) for t in fac_tiles}
    supY = {t: make_supply(des_Y, F_Y, "Y", t, cap_Y, None) for t in data_tiles} if F_Y else {}
    supplies = list(supT.values()) + list(supY.values())
    # data tiles: local (per tile) or delivered stock; factory tiles: stock waiting for delivery
    stock_T: dict[int, list[State]] = {t: (supT[t].stock if (per_tile and t in supT) else []) for t in tiles}
    fstock: dict[int, list[State]] = {t: supT[t].stock for t in chip.factory_tiles} if n_ft else {}
    stock_Y: dict[int, list[State]] = {t: (supY[t].stock if t in supY else []) for t in tiles}
    demand = Demand(ops, chain)
    t_counter = n_done = sweep = 0
    time = 0.0
    P_tot = P_act = P_T = P_Y = pe_sum = 0.0
    n_rounds = 0
    zone_peak = 0
    last_end: dict[str, float] = {}             # when each live patch's last round ended (decision 35)
    n_T = n_S = n_Sc = 0
    peak_ions, peak_break = 0, {}
    prof = QubitProfile()
    min_ts, max_ts = math.inf, -math.inf
    agg = {key: RunningSum() for key in
           ("live_patches", "zone_fill", "T_consumed_per_sweep", "Y_consumed_per_sweep", "t_sweep",
            "cycles_per_sweep", "t_move_per_sweep")}
    sweeps: list[SweepRecord] = []
    visits: list[VisitRecord] = []
    fast_forward = skip_idle and not record_trace
    stall = 0
    stall_limit = int(20 * (L_T + L_Y + k + 10))
    resident: dict[int, dict[str, tuple[int, list]]] = {t: {} for t in tiles}   # zone contents: label -> unload trip
    pending_deliveries: list[tuple[int, int]] = []
    transport = 0.0
    n_cross = n_ret = n_deliv = 0
    entry_peak = 0
    window = model.placement_window
    next_boundary = window if window else None
    iv = RoundInterval(model, hw, d)            # decision 71: tuned round interval (off: every sweep)
    stale: set[int] = set()                     # data patches that skipped the last sweep (71d)
    tile_wait: Counter = Counter()              # per tile: cycles spent waiting for the busiest (71f)
    tile_saved: Counter = Counter()             # per tile: visits saved by skipping (71k)
    cycles_saved = 0                            # lockstep cycles saved by skipping (71k)

    dlab = {p: f"D{p}" for p in patches}
    klab: dict[tuple, str] = {}                 # factory patch key -> label

    def record(n_live: int, zone_fill: float, tT: int, tY: int, t_sweep: float, n_cyc: int,
               t_move: float) -> None:
        nonlocal min_ts, max_ts
        agg["live_patches"].add(n_live)
        agg["zone_fill"].add(zone_fill)
        agg["T_consumed_per_sweep"].add(tT)
        agg["Y_consumed_per_sweep"].add(tY)
        agg["t_sweep"].add(t_sweep)
        agg["cycles_per_sweep"].add(n_cyc)
        agg["t_move_per_sweep"].add(t_move)
        min_ts = min(min_ts, t_sweep)
        max_ts = max(max_ts, t_sweep)

    def next_op(p: int) -> int | None:
        c = chain[p]
        return c[ptr[p]] if ptr[p] < len(c) else None

    def next_partner_tile(p: int) -> int | None:
        c = chain[p]
        if ptr[p] + 1 >= len(c):
            return None
        nop = ops[c[ptr[p] + 1]]
        if nop.kind != "CNOT":
            return None
        q = nop.patches[1] if nop.patches[0] == p else nop.patches[0]
        return serve.get(q)

    def borders(a: int, b: int) -> list:
        return chip.borders(a, b) if a != b else []

    # Route and queue times depend only on the slots travelled and the patches queued (hw, d and the
    # chip are fixed within a schedule), so each value is computed once.
    route_cache: dict[int, float] = {}
    queue_cache: dict[int, float] = {}
    n_entries, tile_side, n_crystals = chip.entries, chip.T, hw.crystals(d)

    def route_t(m: int) -> float:
        v = route_cache.get(m)
        if v is None:
            v = route_cache[m] = route_time(hw, d, m)
        return v

    def queue_t(n: int) -> float:
        v = queue_cache.get(n)
        if v is None:
            v = queue_cache[n] = queue_time(hw, d, n)
        return v

    def move_phase(by_tile: dict[int, list[tuple[int, list]]], extra: Counter | None = None) -> float:
        """One move phase: per zone the longest route or its busiest entry (``layout.phase_time``),
        then the busiest tile border."""
        nonlocal entry_peak
        border: dict = dict(extra) if extra else {}
        t_max = 0.0
        for t, trips in by_tile.items():
            if not trips:
                continue
            m_max = 0
            for m, bs in trips:
                if m > m_max:
                    m_max = m
                for b in bs:
                    border[b] = border.get(b, 0) + 1
            through = math.ceil(len(trips) / n_entries)
            t_max = max(t_max, route_t(m_max), queue_t(through))
            entry_peak = max(entry_peak, through * n_crystals)
        for n in border.values():
            t_max = max(t_max, queue_t(math.ceil(n / tile_side)))
        return t_max

    pth0, pth1 = hw.p_th, p_th_eff(hw.p_th, model.alpha_th, 1)
    es = ErasureScale(hw, model)                # v1.7: erasure factor in A per distance (1 without)
    pA0, pA1 = p_logical(hw.p_2q, d, es.A_of(d), pth0), p_logical(hw.p_2q, d, es.A_of(d), pth1)

    A, p2q, T2 = es.A_of(d), hw.p_2q, hw.T2
    every_T = model.s_correction_policy == "always"

    def place_orders() -> None:
        """Orders (decision 38) and, with factory tiles, deliveries to the tiles that will need them."""
        nonlocal n_deliv
        if F_T:
            dem: Counter = Counter()
            for p, n in demand.per_patch("T", ptr, L_T):
                dem[serve[p]] += n
            if per_tile:
                for t in fac_tiles:
                    supT[t].order(dem[t])
            else:
                # Supply that can still serve the forecast: a state already delivered to a data tile
                # serves that tile only, so a tile's surplus does not count toward another tile's demand
                # (counting it left the last T gates of a run waiting for a state that sat elsewhere).
                have = (sum(min(len(stock_T[t]), dem[t]) for t in data_tiles)
                        + sum(len(sp.stock) + sp.pending() for sp in supT.values()))
                total = sum(dem.values())
                for ft in chip.factory_tiles:
                    have = supT[ft].order(total, supply=have)
                while True:
                    srcs = [ft for ft in chip.factory_tiles if fstock[ft]]
                    if not srcs:
                        break
                    if jit:                 # to the tile furthest short of its forecast demand
                        short = [(dem[t] - len(stock_T[t]), -t) for t in data_tiles
                                 if dem[t] > len(stock_T[t]) and len(stock_T[t]) < cap_T and free[t]]
                    else:                   # keep every data tile's stock full, emptiest first
                        short = [(-len(stock_T[t]), -t) for t in data_tiles
                                 if len(stock_T[t]) < cap_T and free[t]]
                    if not short:
                        break
                    t = -max(short)[1]
                    src = min(srcs, key=lambda ft: (len(borders(ft, t)), ft))
                    st = fstock[src].pop(0)
                    give_back(st.slot)
                    st.slot = take(t)
                    stock_T[t].append(st)
                    pending_deliveries.append((src, t))
                    n_deliv += 1
        if F_Y:
            dem_S: Counter = Counter()
            dem_Ty: Counter = Counter()
            for p, n in demand.per_patch("S", ptr, L_Y):
                dem_S[serve[p]] += n
            for p, n in demand.per_patch("T", ptr, L_Y):
                dem_Ty[serve[p]] += n
            corr = Counter(serve[p] for p, cs in pending.items() for c in cs if c.needs_S and not c.s_done)
            for t in data_tiles:
                n = dem_Ty[t]
                supY[t].order(dem_S[t] + corr[t] + (n if every_T else (n + 1) // 2))

    place_orders()                              # what the first operations will need

    while n_done < len(ops):
        if sweep >= max_sweeps:
            return ScheduleResult(False, "sweep limit reached")
        if error_limit is not None and P_tot + P_T + P_Y > error_limit + 1e-12:
            # decision 66: the total never falls, so this point is already over budget
            return ScheduleResult(False, f"error over budget: stopped at sweep {sweep}, P_mem {P_tot:.2e} + "
                                  f"P_T {P_T:.2e} + P_Y {P_Y:.2e} > {error_limit:.2e}", runtime=time,
                                  n_sweeps=sweep, P_mem=P_tot, P_T=P_T, P_Y=P_Y)
        t_s = time
        if next_boundary is not None and n_done >= next_boundary:
            start = next((i for i, x in enumerate(done) if not x), len(ops))
            serve = rebalance(patches, data_tiles, cnot_pairs(ops, start, window), serve, one_visit)
            next_boundary += window
        resident_at_start = resident
        deliveries_in = bool(pending_deliveries)
        corrs_at_start = [c for cs in pending.values() for c in cs] if fast_forward else []

        # ---- 1. ready operations and S-correction candidates (as v1.1) -----------------------------
        cause: dict[int, str] = {}
        ready: list[tuple[float, int, str, int]] = []
        scorr_for: dict[int, int] = {}
        for oid in cand:
            op = ops[oid]
            if any(next_op(p) != oid for p in op.patches):
                continue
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

        # ---- 2-3. select operations; each gets the tile whose zone runs it ------------------------
        used: set[int] = set()
        stock = {"T": stock_T, "Y": stock_Y}
        taken = {"T": Counter(), "Y": Counter()}        # states taken per tile, oldest first
        load = Counter({t: 0 for t in data_tiles})
        load.update(serve[p] for p in live)
        groups: list[dict] = []
        for _, _, what, x in ready:
            if what == "scorr":
                p, blocked_op = x, scorr_for[x]
                t = serve[p]
                if p in used:
                    cause.setdefault(blocked_op, "zone")
                    continue
                if taken["Y"][t] >= len(stock_Y[t]):
                    cause.setdefault(blocked_op, "factory")
                    continue
                st = stock_Y[t][taken["Y"][t]]
                taken["Y"][t] += 1
                used.add(p)
                groups.append({"kind": "S_CORR", "patches": (p,), "op": None, "helper": "Y", "tile": t,
                               "after": {p: t}, "cross": False, "state": st})
                cause.setdefault(blocked_op, "reaction")
                continue
            op = ops[x]
            if any(p in used for p in op.patches):
                cause.setdefault(x, "zone")
                continue
            h = HELPER.get(op.kind)
            cross = False
            if op.kind == "CNOT" and serve[op.patches[0]] != serve[op.patches[1]]:
                npt = {p: next_partner_tile(p) for p in op.patches}
                trav = traveller(op, npt, serve, load)
                other = op.patches[1] if trav == op.patches[0] else op.patches[0]
                t_exec = serve[other]
                stays = may_stay(t_exec, load)
                after = {other: t_exec, trav: t_exec if stays else serve[trav]}
                cross = True
            else:
                t_exec = serve[op.patches[0]]
                after = {p: serve[p] for p in op.patches}
            st = None
            if h and taken[h][t_exec] >= len(stock[h][t_exec]):
                cause.setdefault(x, "factory")
                continue
            if iv.refresh and any(p in stale for p in op.patches):
                # 71d: a patch that skipped the last sweep gets a round first; the gate goes next sweep
                cause.setdefault(x, "refresh")
                iv.refresh_waits += 1
                continue
            if h:
                st = stock[h][t_exec][taken[h][t_exec]]
                taken[h][t_exec] += 1
            if cross and after[trav] == t_exec:
                load[serve[trav]] -= 1
                load[t_exec] += 1
            used.update(op.patches)
            groups.append({"kind": op.kind, "patches": op.patches, "op": x, "helper": h, "tile": t_exec,
                           "after": after, "cross": cross, "state": st})
        executed_ids = {g["op"] for g in groups if g["op"] is not None}
        for oid in cand:
            if oid not in executed_ids and all(next_op(p) == oid for p in ops[oid].patches):
                cause.setdefault(oid, "zone")

        # ---- 4. pack each tile's live patches into visits ---------------------------------------
        taken_T, taken_Y = taken["T"], taken["Y"]
        tile_groups: dict[int, list] = defaultdict(list)
        tile_meta: dict[int, list] = defaultdict(list)
        trips: dict[str, tuple[tuple[int, list], tuple[int, list]]] = {}   # label -> (load, unload)
        relocate: dict[int, Slot] = {}
        no_room: set[int] = set()                     # would stay in another tile but found no free slot
        sink: dict[str, tuple] = {}                   # helper and factory patches: label -> (accumulator, weight, distance)
        cnot_labs: set[str] = set()                   # patches whose round follows a transversal CNOT
        ions_stock = ions_y = ions_factory = 0

        def data_item(p: int, t: int, after_t: int) -> tuple[int, str]:
            s = loc[p]
            ld = (chip.distance(s, t), borders(s.tile, t))
            if after_t == t and s.tile != t:
                new = take(t)
                if new is None:                       # no room: go back where it came from
                    dest = s
                    no_room.add(p)
                else:
                    relocate[p] = new
                    dest = new
            elif after_t == t:
                dest = s
            else:
                dest = s                              # returning traveller: back to its own slot
            un = (chip.distance(dest, t), borders(t, dest.tile))
            lab = dlab[p]
            trips[lab] = (ld, un)
            return (ion, lab)

        def state_item(st: State, kind: str, name: str, t: int) -> tuple[int, str]:
            """A stored (or consumed) state: it sits in the slot it took when it was made."""
            nonlocal ions_stock
            lab = f"{kind}{st.sid}"
            m = chip.distance(st.slot, t)
            trips[lab] = ((m, []), (m, []))
            sink[lab] = (st, 1.0, d)
            ions_stock += ion
            return (ion, lab)

        def factory_item(it: tuple, t: int, live_f: set) -> tuple[int, str]:
            """A patch of a factory or Y-preparation unit, in one of the tile's reserved slots."""
            nonlocal ions_stock, ions_y, ions_factory
            x, key, name, dist, acc, w = it
            lab = klab.get(key)
            if lab is None:
                lab = klab[key] = key_label(key)
            sl = fslot.get(lab)
            if sl is None:
                sl = fslot[lab] = pool[t].pop(0) if pool[t] else chip.slots[t][0]
            live_f.add(lab)
            m = chip.distance(sl, t)
            trips[lab] = ((m, []), (m, []))
            sink[lab] = (acc, w, dist)
            if name == "Yprep":
                ions_y += x                           # a Y-preparation unit at work
            elif name in HELPER_NAMES:
                ions_stock += x                       # a finished state held by its unit
            else:
                ions_factory += x
            return (x, lab)

        in_group: set[int] = set()
        for g in groups:
            t = g["tile"]
            items = [data_item(p, t, g["after"][p]) for p in g["patches"]]
            in_group.update(g["patches"])
            if g["state"] is not None:
                items.append(state_item(g["state"], g["helper"], g["helper"], t))
            if g["kind"] in TWO_PATCH_KINDS:
                cnot_labs.update(lab for _, lab in items)
            tile_groups[t].append(items)
            tile_meta[t].append(g)
        data_now = live | {g["patches"][0] for g in groups if g["kind"] == "INIT"}
        singles: dict[int, list] = defaultdict(list)
        skipped: dict[int, list] = defaultdict(list)   # 71c: per tile, patches with no round this sweep
        skipped_labs: list[str] = []
        skipped_data: set[int] = set()
        eligible: list[str] = []                       # labels that may skip and get a round this sweep
        stock_labs: set[str] = set()                   # stored states charged by the table (data_and_stock)
        if iv.on:
            # patches that keep their round: a ready gate waiting for zone room or for its refresh
            keep_round = {p for oid, c in cause.items() if c in ("zone", "refresh") for p in ops[oid].patches}
            for p in sorted(data_now - in_group):
                t = serve[p]
                if p in live and p not in pending and p not in keep_round and loc[p].tile == t:
                    lab = dlab[p]
                    le = last_end.get(lab)
                    if le is not None and iv.skips(t_s - le):
                        skipped[t].append((ion, lab))
                        skipped_labs.append(lab)
                        skipped_data.add(p)
                        continue
                    eligible.append(lab)
                singles[t].append(data_item(p, t, t))
        else:
            for p in sorted(data_now - in_group):
                singles[serve[p]].append(data_item(p, serve[p], serve[p]))

        def stock_single(st: State, kind: str, name: str, t: int) -> None:
            nonlocal ions_stock
            if iv.stock:
                lab = f"{kind}{st.sid}"
                stock_labs.add(lab)
                le = last_end.get(lab)
                if le is not None and iv.skips(t_s - le):
                    ions_stock += ion
                    skipped[t].append((ion, lab))
                    skipped_labs.append(lab)
                    return
                eligible.append(lab)
            singles[t].append(state_item(st, kind, name, t))

        live_f: set[str] = set()
        for t in tiles:
            for st in stock_T[t][taken_T[t]:]:
                stock_single(st, "T", "Tstock", t)
            for st in stock_Y[t][taken_Y[t]:]:
                stock_single(st, "Y", "Ystock", t)
            for st in fstock.get(t, ()):
                stock_single(st, "T", "Tstock", t)
            fgroups: list[list] = []
            fsingles: list = []
            for sp in (supT.get(t), supY.get(t)):
                if sp is not None:
                    sp.items(fgroups, fsingles)
            for it in fsingles:
                singles[t].append(factory_item(it, t, live_f))
            for grp in fgroups:
                tile_groups[t].append([factory_item(it, t, live_f) for it in grp])
                tile_meta[t].append({"kind": "FCNOT", "patches": ()})
                cnot_labs.update(lab for _, lab in tile_groups[t][-1])   # lowers the threshold like any CNOT
        for lab in [lab for lab in fslot if lab not in live_f]:    # a unit's patch is gone: its slot is free
            sl = fslot.pop(lab)
            bisect.insort(pool[sl.tile], sl, key=slot_key)
        if iv.stock:
            stock_labs.update(f"{g['helper']}{g['state'].sid}" for g in groups if g["state"] is not None)
        bins = {t: _pack(tile_groups[t], singles[t], S) for t in tiles}
        # a skipping patch is still on the chip, only not in a visit
        n_live_patches = sum(len(b[2]) for t in tiles for b in bins[t]) + len(skipped_labs)

        # ---- 5. lockstep cycles: unload, load, gates ---------------------------------------------
        n_cycles = max((len(b) for b in bins.values()), default=0)
        saved_now: dict[int, int] = {}
        cyc_saved_now = 0
        if skipped_labs:                             # 71k: against packing every patch, per tile
            for t, items in skipped.items():
                saved_now[t] = len(_pack(tile_groups[t], singles[t] + items, S)) - len(bins[t])
            cyc_saved_now = max(len(bins[t]) + saved_now.get(t, 0) for t in tiles) - n_cycles
            tile_saved.update(saved_now)
            cycles_saved += cyc_saved_now
            iv.visits_saved += sum(saved_now.values())
            iv.rounds_skipped += len(skipped_labs)
        wait_now = {t: n_cycles - len(bins[t]) for t in tiles}
        tile_wait.update(wait_now)
        durations = []
        t_move_sweep = 0.0
        extra = Counter()
        for src, dst in pending_deliveries:
            extra.update(borders(src, dst))
        pending_deliveries = []
        for c in range(n_cycles):
            nxt = {t: (list(bins[t][c][2]) if c < len(bins[t]) else []) for t in tiles}
            keep = {t: (set(nxt[t]) & set(resident[t]) if model.zone_residency else set()) for t in tiles}
            # decision 34: patches in the zone's next visit stay; only the others leave and arrive
            unloading = {t: [trip for lab, trip in resident[t].items() if lab not in keep[t]] for t in tiles}
            loading = {t: [trips[lab][0] for lab in nxt[t] if lab not in keep[t]] for t in tiles}
            t_un = move_phase(unloading)
            t_ld = move_phase(loading, extra if c == 0 else None)
            gate = 0.0
            for t in tiles:
                if c >= len(bins[t]):
                    continue
                gk = {tile_meta[t][i]["kind"] for i in bins[t][c][1]}
                cool_off = model.zone_residency and not loading[t]       # nothing new: no post-transport cooling
                gate = max(gate, hw.gate_time(extra_2q_layers=1 if (gk & TWO_PATCH_KINDS or "FCNOT" in gk) else 0,
                                              extra_1q_layers=1 if gk & ONE_Q_LAYER_KINDS else 0,
                                              helper_readout=bool(gk & set(HELPER)))
                           - (hw.t_cool if cool_off else 0.0))
            cyc = t_un + t_ld + gate
            if record_trace:
                for t in tiles:
                    if c < len(bins[t]):
                        ions_used, gidx, labels = bins[t][c]
                        visits.append(VisitRecord(
                            sweep, c, t_s + sum(durations), cyc, int(ions_used), list(labels),
                            [tile_meta[t][i]["kind"] + "(" + ",".join(f"D{p}" for p in tile_meta[t][i]["patches"]) + ")"
                             for i in gidx if tile_meta[t][i]["kind"] != "FCNOT"], tile=t))
            durations.append(cyc)
            t_move_sweep += t_un + t_ld
            resident = {t: {lab: trips[lab][1] for lab in nxt[t]} for t in tiles}
        t_sweep = sum(durations)
        transport += t_move_sweep
        if not n_cycles and skipped_labs:
            # 71g: every patch skips and nothing else is live: no visits; time moves to the first due round
            t_sweep = min(last_end[lab] for lab in skipped_labs) + iv.tau - t_s

        # ---- 5a. this sweep's rounds: each patch at its own p_eff (decision 35) ---------------------
        # (simulated + tuned, decision 71e: p_L at p_2q times the table's ratio for the patch's gap)
        ends: dict[str, float] = {}
        t_cur = t_s
        pe_sweep = 0.0
        n_data_rounds = 0
        for c, cyc in enumerate(durations):
            for t in tiles:
                if c >= len(bins[t]):
                    continue
                if bins[t][c][0] > zone_peak:
                    zone_peak = int(bins[t][c][0])
                for lab in bins[t][c][2]:
                    idle = t_cur - last_end.get(lab, t_cur)
                    pe = p2q + (idle / T2 if idle > 0.0 else 0.0)
                    cn = lab in cnot_labs
                    sk = sink.get(lab)
                    if sk is None:                     # a data patch
                        if iv.simulated:
                            P_tot += (pA1 if cn else pA0) * iv.ratio(idle)
                        else:
                            P_tot += p_logical(pe, d, A, pth1 if cn else pth0)
                        P_act += pA1 if cn else pA0
                        pe_sweep += pe
                        n_data_rounds += 1
                    elif sk[1]:
                        if iv.simulated and lab in stock_labs:
                            sk[0].e += sk[1] * (pA1 if cn else pA0) * iv.ratio(idle)
                        else:
                            sk[0].e += sk[1] * patch_error(pe, sk[2], es.A_of(sk[2]), pth1 if cn else pth0, p2q)
                    ends[lab] = t_cur + cyc
            t_cur += cyc
        for lab in skipped_labs:                       # a skipping patch keeps its clock (71c)
            ends[lab] = last_end[lab]
        last_end = ends
        stale = skipped_data
        pe_sum += pe_sweep
        n_rounds += n_data_rounds
        for g in groups:                              # a consumed state's error is booked now (decision 36)
            if g["state"] is not None:
                if g["helper"] == "T":
                    P_T += g["state"].e
                else:
                    P_Y += g["state"].e
                give_back(g["state"].slot)            # its slot is free again

        # ---- 5b. complete operations (as v1.1) and move patches -----------------------------------
        time_end = t_s + t_sweep
        for g in groups:
            if g["cross"]:
                n_cross += 1
                n_ret += sum(1 for p, a in g["after"].items() if a != g["tile"])
            for p, a in g["after"].items():
                serve[p] = a
                if p in no_room:                      # it went back: its tile is where its slot is
                    serve[p] = loc[p].tile
                    if g["cross"]:
                        n_ret += 1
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
                nxt_op = next_op(p)
                if nxt_op is not None:
                    cand.add(nxt_op)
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
                            corr.needs_S = False
                            needs = False
                            break
                pending.setdefault(p, []).append(Correction(oid, sweep + k - 1, needs))
        for p, new in relocate.items():
            give_back(loc[p])
            loc[p] = new
        for p in no_room - set().union(*(g["after"] for g in groups)) if groups else no_room:
            serve[p] = loc[p].tile                    # a single relocating after a window boundary
        for t in tiles:
            if taken_T[t]:
                del stock_T[t][:taken_T[t]]
            if taken_Y[t]:
                del stock_Y[t][:taken_Y[t]]

        close_windows(pending, sweep, time_end, t_reaction)
        for oid, c in cause.items():
            if not done[oid]:
                waits[oid][c] += t_sweep

        # ---- 5c. supply: one round per sweep per working unit; orders; factory tiles deliver -------
        versions = [sp.version for sp in supplies]
        for sp in supplies:
            sp.step()
        if any(sp.hopeless for sp in supplies):
            return ScheduleResult(False, "factory check cannot pass (inputs too poor)")
        place_orders()
        supply_quiet = versions == [sp.version for sp in supplies]
        for sp in supplies:                           # a finished state is its factory's patch, renamed
            for new, old in sp.births:
                new_lab, old_lab = key_label(new), key_label(old)
                if old_lab in last_end:
                    last_end[new_lab] = last_end[old_lab]
                for res in resident.values():
                    if old_lab in res:
                        res[new_lab] = res.pop(old_lab)
            sp.births.clear()

        # ---- 5d. records ------------------------------------------------------------------------
        ions_data = ion * len(data_now)
        total_ions = ions_data + ions_factory + ions_y + ions_stock
        if total_ions > peak_ions:
            peak_ions = total_ions
            peak_break = {"data": ions_data, "factory": ions_factory, "y_units": ions_y, "stock": ions_stock}
        executed_now = sum(1 for g in groups if g["op"] is not None)
        all_bins = [b for t in tiles for b in bins[t]]
        zone_fill = (sum(b[0] for b in all_bins) / len(all_bins)) / S if all_bins else 0.0
        n_taken_T, n_taken_Y = sum(taken_T.values()), sum(taken_Y.values())
        if record_trace:
            sweeps.append(SweepRecord(
                sweep, t_s, t_sweep, len(all_bins), n_live_patches, int(sum(b[0] for b in all_bins)), zone_fill,
                n_taken_T, n_taken_Y, sum(len(v) for v in stock_T.values()) + sum(len(v) for v in fstock.values()),
                sum(len(v) for v in stock_Y.values()), executed_now,
                pe_sweep / n_data_rounds if n_data_rounds else p2q, n_cycles=n_cycles, t_move=t_move_sweep))
        prof.add(t_sweep, ions_data, ions_factory, ions_y, ions_stock)
        record(n_live_patches, zone_fill, n_taken_T, n_taken_Y, t_sweep, n_cycles, t_move_sweep)
        stall = 0 if executed_now or any(g["kind"] == "S_CORR" for g in groups) else stall + 1
        if stall > stall_limit:
            return ScheduleResult(False, "schedule stalled (no progress)")
        time = time_end
        sweep += 1

        # ---- fast-forward over sweeps that repeat this one (as v1.1) ------------------------------
        # Idle (nothing ran), nothing happened in any factory, nothing was delivered, no patch relocated,
        # every zone ended as it began, and no placement window is due: the next sweeps repeat this one,
        # cycle for cycle, until a decoder window resolves or a factory reaches the end of a phase.
        if not (fast_forward and not groups and not relocate and not no_room and not deliveries_in
                and not pending_deliveries and resident == resident_at_start and supply_quiet
                and (next_boundary is None or n_done < next_boundary)):
            continue
        quiet = min((sp.quiet_rounds() for sp in supplies), default=math.inf)
        if quiet < 1:
            continue
        if iv.on:
            # 71g: a repeat must hold the same patches in its visits (see scheduler.schedule)
            if not n_cycles or "refresh" in cause.values() or iv.due_before_next([time_end - last_end[x] for x in eligible]):
                continue
            quiet = min(quiet, iv.repeats_while_skipping([time_end - last_end[x] for x in skipped_labs], t_sweep))
            if quiet < 1:
                continue
        # corrections open when this sweep began, including any pruned at its end (resolved by now)
        open_corrs = [c for c in corrs_at_start if not c.resolved(t_s)]
        waiting = [(oid, c) for oid, c in cause.items() if not done[oid]]
        dP = dA = dpe = 0.0
        n_past = 0                                     # rounds per repeat charged past the table (71i)
        incs: list[tuple] = []
        for c, cyc in enumerate(durations):          # in a repeat, a patch has waited the rest of the sweep
            gap = t_sweep - cyc
            pe = p2q + gap / T2
            if iv.simulated:
                rr, past = iv.curve.ratio(gap)
                pL_data = pA0 * rr
            else:
                rr, past = 1.0, False
                pL_data = p_logical(pe, d, A, pth0)
            for t in tiles:
                if c >= len(bins[t]):
                    continue
                for lab in bins[t][c][2]:
                    sk = sink.get(lab)
                    if sk is None:
                        dP += pL_data
                        dA += pA0
                        dpe += pe
                        n_past += past
                    elif sk[1]:
                        if iv.simulated and lab in stock_labs:
                            incs.append((sk[0], sk[1] * pA0 * rr))
                            n_past += past
                        else:
                            incs.append((sk[0], sk[1] * patch_error(pe, sk[2], es.A_of(sk[2]), pth0, p2q)))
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
            transport += t_move_sweep
            P_tot += dP
            P_act += dA
            pe_sum += dpe
            n_rounds += n_data_rounds
            tile_wait.update(wait_now)
            if iv.on:
                iv.past_table += n_past
                iv.rounds_skipped += len(skipped_labs)
                iv.visits_saved += sum(saved_now.values())
                tile_saved.update(saved_now)
                cycles_saved += cyc_saved_now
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
            record(n_live_patches, zone_fill, 0, 0, t_sweep, n_cycles, t_move_sweep)
            stall += 1
            if stall > stall_limit:
                return ScheduleResult(False, "schedule stalled (no progress)")
            time = time_end
            sweep += 1
        ends = {}
        t_cur = time - t_sweep                         # the idle clocks, as the last repeated sweep left them
        for c, cyc in enumerate(durations):
            for t in tiles:
                if c < len(bins[t]):
                    for lab in bins[t][c][2]:
                        ends[lab] = t_cur + cyc
            t_cur += cyc
        for lab in skipped_labs:
            ends[lab] = last_end[lab]
        last_end = ends

    t_final = move_phase({t: list(r.values()) for t, r in resident.items()})   # the last visits' unload
    time += t_final
    transport += t_final

    # ---- results -----------------------------------------------------------------------------------
    runtime = time
    shares = Counter()
    cur = max(range(len(ops)), key=lambda i: (op_end[i], i)) if ops else None
    while cur is not None:
        shares.update(waits[cur])
        shares["zone"] += op_tsweep[cur]
        deps = ops[cur].deps
        cur = max(deps, key=lambda i: (op_end[i], i)) if deps else None
    total = sum(shares.values()) or 1.0
    causes = ("zone", "factory", "reaction") + (("refresh",) if iv.on else ())
    bottleneck = {c: shares.get(c, 0.0) / total for c in causes}

    T_rounds = None
    if random_T and n_T:
        made_T = sorted(x for sp in supT.values() for x in sp.made())
        T_rounds = made_T[n_T - 1] if len(made_T) >= n_T else math.inf
    t_min = (hw.gate_time() - hw.t_cool) if model.zone_residency else hw.gate_time() + route_time(hw, d, 1)
    lb = _lower_bounds(ops, hw, d, n_T, n_S + n_Sc, sum(fT.values()), F_Y * len(data_tiles),
                       des_T.cycle if des_T else math.inf, des_Y.cycle if des_Y else math.inf,
                       t_reaction, T_rounds, t_min=t_min)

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
        n_cross_tile=n_cross,
        n_returns=n_ret,
        n_deliveries=n_deliv,
        layout={"G": G, "data_tiles": len(data_tiles), "idle_tiles": len(all_data_tiles) - len(data_tiles),
                "factory_tiles": n_ft, "zone_side_slots": z,
                "rings": chip.R, "tile_side_slots": chip.T, "crystals_per_patch": hw.crystals(d),
                "entry_peak_crystals": entry_peak, "helper_placement": model.helper_placement,
                "slots_per_tile": len(chip.slots[0]),
                "reserved_slots": (f * n_fT if per_tile else 0) + F_Y * n_fY,     # per data tile (fullest)
                "reserved_slots_factory_tile": f * n_fT if n_ft else 0,
                "F_T_total": sum(fT.values()), "F_Y_total": F_Y * len(data_tiles),
                # chip size in trap places, ions (decision 62a): every zone, plus every storage slot
                # (each holds one patch of this distance)
                "zone_places": int(S), "storage_places": ion * sum(len(chip.slots[t]) for t in tiles),
                "chip_places": G * int(S) + ion * sum(len(chip.slots[t]) for t in tiles)},
        interval=iv.summary(n_rounds, {"cycles_saved": cycles_saved,
                                       "cycles_saved_per_tile": [tile_saved[t] for t in tiles]}),
        tile_wait_cycles=[tile_wait[t] for t in tiles],
        sweeps=sweeps,
        visits=visits,
    )
