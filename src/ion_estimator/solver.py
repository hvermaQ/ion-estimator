"""The solver: scan our choices, reject invalid points, keep the Pareto frontier
(docs/inputs_outputs.md, docs/error_model.md).

Scan: synthesis total P_syn (circuits with rotations; decision 48) × factory design (decision 45,
pruned by need before scheduling) × d × F_T × F_Y, and on the tiled chip × tile count (decision 55) ×
factory placement, distributed or centralized on n_F factory tiles (decision 57).

Points are scheduled cheapest first, and a point is skipped when an accepted point already has fewer
qubits and a shorter runtime than the point's floors (decision 60): it cannot reach the frontier.
A point is also skipped when the same choices were already accepted at a smaller distance: a larger
distance adds qubits and never shortens the schedule (larger patches, fewer per visit, longer trips,
longer factory phases), so it cannot reach the frontier either.
Among choices with the same qubits and runtimes within 5%, the smaller chip is kept (decision 62a).

Error accounting (decisions 15, 36, 37):
    P_fail ≈ P_mem + P_T + P_Y + P_syn,   accepted if   P_mem + P_T + P_Y ≤ ε − P_syn.
P_mem is the data patches' rounds; P_T and P_Y are the running errors of the states the schedule
consumed. P_syn fixes the T count per rotation before lowering, so each P_syn value is lowered and
scheduled on its own.

Random draws (factory attempts, S corrections; model ``factory_output`` / ``s_correction_policy``):
each point is scheduled once per seed. Runtime and error terms are the means over seeds (the failure
probability is an expectation over the draws); peak qubits is the maximum; the runtime spread is
reported alongside. Seeds are shared by all points, so points are compared on the same draws.
"""

from __future__ import annotations

import math
import random
import statistics
from dataclasses import dataclass, field, replace

from .circuit import Circuit
from .config import HardwareConfig, ModelConfig
from .decoder import DecoderModel
from .erasure import loss_overheads
from .factories import FactoryChoice, YStateSupply, factory_choices, make_factory, prune_designs
from .hardware import HardwareModel
from .layout import route_time
from .lowering import LoweredCircuit, count_synthesised_rotations, lower
from .qec import ions_per_patch, p_logical
from .scheduler import ScheduleResult, _lower_bounds, schedule
from .tiled import peak_live_data, schedule_tiled

DEFAULT_TILES = (1, 4, 16, "max")            # tile counts tried on a generation file (decision 55)
TIE_RUNTIME = 0.05                           # runtimes this close count as equal for the chip tie-break (62a)


@dataclass
class PointResult:
    d: int
    F_T: int
    F_Y: int
    accepted: bool
    reasons: list[str] = field(default_factory=list)
    physical_qubits: int = 0
    qubit_breakdown: dict[str, int] = field(default_factory=dict)
    runtime: float = 0.0
    lower_bound: dict[str, float] = field(default_factory=dict)
    P_fail: float = 0.0
    P_mem: float = 0.0
    P_mem_idle: float = 0.0
    P_mem_active: float = 0.0
    P_T: float = 0.0
    P_Y: float = 0.0
    P_syn: float = 0.0
    error_shares: dict[str, float] = field(default_factory=dict)
    bottleneck_shares: dict[str, float] = field(default_factory=dict)
    n_sweeps: int = 0
    mean_p_eff: float = 0.0
    t_reaction: float = 0.0
    t_sweep_range: tuple[float, float] = (0.0, 0.0)
    n_T: int = 0
    n_S_gates: int = 0
    n_S_corrections: float = 0               # mean over seeds when S corrections are random
    profile_summary: dict = field(default_factory=dict)
    n_seeds: int = 1
    runtime_spread: dict[str, float] = field(default_factory=dict)   # over seeds: min, median, p90, max, std
    factory_tiles: int = 0                   # tiled chip, helper_placement = factory_tiles
    transport_share: float = 0.0             # fraction of the runtime spent in move phases (tiled chip)
    n_cross_tile: float = 0                  # CNOTs between tiles (tiled chip)
    layout: dict = field(default_factory=dict)
    factory_design: str = ""                 # the catalogue entry this point used (decision 45)
    t_per_rotation: int = 0                  # T gates per rotation at this point's P_syn (decision 48)
    zone_ions: int = 0                       # zone size this point was scheduled with (decision 49)
    blueprint: dict = field(default_factory=dict)   # the machine this point needs (decision 49)
    placement: str = ""                      # "distributed", "centralized" or "one zone" (decision 57)
    avg_qubits: float = 0.0                  # live ions weighted by time (decision 62c)
    chip_places: int = 0                     # trap places: zone places x tiles + storage places (62a)
    floors: dict = field(default_factory=dict)      # qubit and runtime floors known before scheduling (60)
    qubit_profile: list = field(default_factory=list)   # [start, data, factory, y_units, stock]; frontier points only
    interval: dict = field(default_factory=dict)        # tuned round interval: counts (decision 71k); {} every sweep
    tile_wait_cycles: list = field(default_factory=list)   # tiled chip: per tile, cycles waiting for the busiest (71f)
    loss: dict = field(default_factory=dict)            # v1.7: losses, runtime bracket, reservoir (decision 72); {} none
    schedule: ScheduleResult | None = field(default=None, repr=False)


@dataclass
class EstimateResult:
    circuit: str
    hardware: str
    model: str
    lowered_counts: dict[str, int]           # at the first synthesis total scanned
    n_patches: int
    n_rotations: int
    t_per_rotation: int                      # at the first synthesis total scanned
    budget: dict                             # {"total": ε, "synthesis": [P_syn values scanned]}
    points: list[PointResult]
    frontier: list[PointResult]
    hardware_base: str = ""                  # the hardware file's own name (without the layout variant)
    G: int | str = 1                         # layout variant (design decision 33)
    crystal_ions: int | None = None
    route_model: str = "flat"
    generation: int | None = None            # roadmap generation of the hardware file (decision 52)
    error_values: str = "assumed"            # "assumed" (config files) or "fitted (<decoder>): ..." (decision 68e)
    round_interval: str = "every_sweep"      # every_sweep or tuned (decision 71)
    n_scheduled: int = 0                    # points scheduled (in ``points`` with those pruned by design)
    n_skipped: int = 0                       # points skipped by their floors (decision 60): counted, not listed
    n_pruned: int = 0                        # factory designs pruned before scheduling (decision 45)
    n_over_budget_floor: int = 0             # points whose error floor is over budget: rejected unscheduled (60)
    n_hopeless: int = 0                      # points whose factory check already failed with fewer patches: unscheduled
    n_zone_too_small: int = 0                # points at distances whose two patches do not fit the zone: unscheduled


def pareto(points: list[PointResult]) -> list[PointResult]:
    """Accepted points that nothing beats on both physical qubits and runtime. Among points with the
    same qubits, those within 5% of the fastest count as equal and the smallest chip is kept
    (decision 62a), so a larger chip is not chosen for nothing."""
    acc = sorted((p for p in points if p.accepted), key=lambda p: (p.physical_qubits, p.runtime))
    front: list[PointResult] = []
    best_rt = float("inf")
    i = 0
    while i < len(acc):
        j = i
        while j < len(acc) and acc[j].physical_qubits == acc[i].physical_qubits:
            j += 1
        fastest = acc[i].runtime
        near = [p for p in acc[i:j] if p.runtime <= fastest * (1 + TIE_RUNTIME)]
        pick = min(near, key=lambda p: (p.chip_places, p.runtime))
        if fastest < best_rt - 1e-15 and pick.runtime < best_rt - 1e-15:
            front.append(pick)
            best_rt = pick.runtime
        elif fastest < best_rt - 1e-15:
            front.append(acc[i])
            best_rt = fastest
        i = j
    return front


def _spread(values: list[float]) -> dict[str, float]:
    v = sorted(values)
    return {"min": v[0], "median": statistics.median(v), "p90": v[min(len(v) - 1, int(0.9 * len(v)))],
            "max": v[-1], "std": statistics.pstdev(v)}


def _combine(runs: list[ScheduleResult]) -> ScheduleResult:
    """One ScheduleResult standing for several seeds: means, with the median run's trace and profile."""
    if len(runs) == 1:
        return runs[0]
    mean = lambda attr: sum(getattr(r, attr) for r in runs) / len(runs)   # noqa: E731
    rep_run = sorted(runs, key=lambda r: r.runtime)[(len(runs) - 1) // 2]
    peak = max(runs, key=lambda r: r.peak_ions)
    lb_keys = runs[0].lower_bound.keys()
    bn_keys = runs[0].bottleneck_shares.keys()
    return replace(
        rep_run,
        runtime=mean("runtime"), n_sweeps=round(mean("n_sweeps")),
        peak_ions=peak.peak_ions, peak_breakdown=peak.peak_breakdown,
        P_mem=mean("P_mem"), P_mem_idle=mean("P_mem_idle"), P_mem_active=mean("P_mem_active"),
        P_T=mean("P_T"), P_Y=mean("P_Y"), zone_peak_ions=max(r.zone_peak_ions for r in runs),
        mean_p_eff=mean("mean_p_eff"), n_S_corrections=mean("n_S_corrections"),
        transport_time=mean("transport_time"), n_cross_tile=mean("n_cross_tile"),
        avg_ions=mean("avg_ions"),
        min_t_sweep=min(r.min_t_sweep for r in runs), max_t_sweep=max(r.max_t_sweep for r in runs),
        decoder_throughput_ok=all(r.decoder_throughput_ok for r in runs),
        lower_bound={k: sum(r.lower_bound[k] for r in runs) / len(runs) for k in lb_keys},
        bottleneck_shares={k: sum(r.bottleneck_shares[k] for r in runs) / len(runs) for k in bn_keys},
    )


def evaluate_point(lc: LoweredCircuit, hw: HardwareModel, model: ModelConfig, d: int, F_T: int,
                   F_Y: int, P_syn: float = 0.0, record_trace: bool = False, factory_tiles: int = 0,
                   factory: FactoryChoice | None = None, placement: str | None = None) -> PointResult:
    """Schedule one point and test it against the one budget (decision 37):
    ``P_mem + P_T + P_Y ≤ ε − P_syn``. ``hw`` carries the tile count of this point; ``placement``
    (``per_tile`` = distributed, ``factory_tiles`` = centralized) overrides the model's (decision 57).
    With ``model.F_T_total``, ``F_T`` is the chip's total number of T factories on the tiled chip."""
    routed = model.route_model == "routed"
    if placement is not None and placement != model.helper_placement:
        model = replace(model, helper_placement=placement)
    factory = factory or make_factory(model.factory, hw)
    ysup = YStateSupply(hw, c_Y=model.factory.c_Y)
    decoder = DecoderModel.from_hardware(hw)
    pr = PointResult(d, F_T, F_Y, accepted=False, factory_tiles=factory_tiles,
                     factory_design=factory.name if F_T else "", t_per_rotation=lc.t_per_rotation,
                     zone_ions=int(hw.S), P_syn=P_syn if lc.n_rotations else 0.0,
                     placement=({"per_tile": "distributed", "factory_tiles": "centralized"}[model.helper_placement]
                                if routed else "one zone"))
    runs: list[ScheduleResult] = []
    n_runs = model.n_seeds if model.randomised else 1
    # decision 66: with one run the point is stopped once it is over budget (several runs are averaged)
    limit = model.error_budget - pr.P_syn if (n_runs == 1 and not record_trace) else None
    for i in range(n_runs):
        rng = random.Random(model.base_seed + i)
        if model.route_model == "routed":
            r = schedule_tiled(lc, hw, model, d, F_T, F_Y, factory, ysup, decoder,
                               record_trace=record_trace, rng=rng, factory_tiles=factory_tiles,
                               F_T_total=F_T if (model.F_T_total and F_T) else None,
                               error_limit=limit)
        else:
            r = schedule(lc, hw, model, d, F_T, F_Y, factory, ysup, decoder,
                         record_trace=record_trace, rng=rng, error_limit=limit)
        if not r.feasible:
            pr.reasons.append(r.reason)
            if r.n_sweeps:                      # stopped over budget (decision 66): figures up to that sweep
                pr.n_sweeps, pr.runtime = r.n_sweeps, r.runtime
                pr.P_mem, pr.P_T, pr.P_Y = r.P_mem, r.P_T, r.P_Y
                pr.P_fail = r.P_mem + r.P_T + r.P_Y + pr.P_syn
            return pr
        runs.append(r)
    sr = _combine(runs)

    P_syn = pr.P_syn
    P_T, P_Y = sr.P_T, sr.P_Y
    P_sched = sr.P_mem + P_T + P_Y
    P_fail = P_sched + P_syn
    pr.n_seeds = len(runs)
    pr.transport_share = sr.transport_time / sr.runtime if sr.runtime else 0.0
    pr.n_cross_tile = sr.n_cross_tile
    pr.layout = dict(sr.layout)
    if len(runs) > 1:
        pr.runtime_spread = _spread([r.runtime for r in runs])

    pr.physical_qubits = sr.peak_ions
    pr.avg_qubits = sr.avg_ions
    pr.chip_places = int(sr.layout.get("chip_places", int(hw.S) + sr.peak_ions))
    pr.qubit_profile = sr.qubit_profile
    for r in runs:
        r.qubit_profile = []
    sr.qubit_profile = []
    pr.qubit_breakdown = sr.peak_breakdown
    pr.runtime = sr.runtime
    pr.lower_bound = sr.lower_bound
    pr.P_fail, pr.P_mem, pr.P_T, pr.P_Y = P_fail, sr.P_mem, P_T, P_Y
    pr.P_mem_idle, pr.P_mem_active = sr.P_mem_idle, sr.P_mem_active
    tot = P_fail or 1.0
    pr.error_shares = {"P_mem": sr.P_mem / tot, "P_T": P_T / tot, "P_Y": P_Y / tot,
                       "P_syn": P_syn / tot}
    pr.bottleneck_shares = sr.bottleneck_shares
    pr.n_sweeps = sr.n_sweeps
    pr.mean_p_eff = sr.mean_p_eff
    pr.t_reaction = sr.t_reaction
    pr.t_sweep_range = (sr.min_t_sweep, sr.max_t_sweep)
    pr.n_T, pr.n_S_gates, pr.n_S_corrections = sr.n_T, sr.n_S_gates, sr.n_S_corrections
    pr.profile_summary = sr.profile_summary
    pr.interval = dict(sr.interval)                 # several seeds: the median run's counts
    pr.tile_wait_cycles = list(sr.tile_wait_cycles)
    # decision 72: ion loss after scheduling; acceptance is unchanged
    pr.loss = loss_overheads(hw, sr.runtime, sr.avg_ions, sr.layout.get("G", 1), hw.gate_time())
    pr.schedule = sr
    ion = 2 * d * d - 1
    pr.blueprint = {
        "d": d, "zone_ions": int(hw.S), "zone_patches": int(hw.S // ion),
        "zone_ions_used": sr.zone_peak_ions, "tiles": sr.layout.get("G", 1),
        "factory_design": pr.factory_design, "F_T": F_T, "F_Y": F_Y, "factory_tiles": factory_tiles,
        "helper_placement": model.helper_placement if model.route_model == "routed" else "one zone",
        "placement": pr.placement, "n_F": sr.layout.get("factory_tiles", 0),
        "F_T_total": sr.layout.get("F_T_total", F_T), "F_Y_total": sr.layout.get("F_Y_total", F_Y),
        "chip_places": pr.chip_places,
        "crystal_ions": hw.crystal_ions if hw.crystal_ions is not None else "patch",
        # what scripts/draw_chip.py needs to draw this machine before any scheduling
        "slots_per_tile": sr.layout.get("slots_per_tile", 0),
        "reserved_slots": sr.layout.get("reserved_slots", 0),
        "reserved_slots_factory_tile": sr.layout.get("reserved_slots_factory_tile", 0),
    }

    tol = 1e-12
    eps_sched = model.error_budget - P_syn
    if P_sched > eps_sched + tol:
        pr.reasons.append(f"error over budget: P_mem {sr.P_mem:.2e} + P_T {P_T:.2e} + P_Y {P_Y:.2e} "
                          f"> {eps_sched:.2e}")
    if sr.peak_ions > hw.N_max:
        pr.reasons.append(f"physical qubits exceed N_max: {sr.peak_ions} > {hw.N_max:g}")
    if hw.t_max is not None and sr.runtime > hw.t_max:
        pr.reasons.append(f"runtime exceeds t_max: {sr.runtime:.3g} s")
    if not sr.decoder_throughput_ok:
        pr.reasons.append("decoder throughput: decoding a round takes longer than t_sweep")
    if any(r.runtime < r.lower_bound["bound"] * (1 - 1e-9) for r in runs):
        pr.reasons.append("INTERNAL: scheduled runtime below lower bound (bug)")
    pr.accepted = not pr.reasons
    return pr


COMPARISON_SPLIT = (1 / 3, 1 / 3, 1 / 3)     # synthesis, helper states, memory


def budget_shares(eps: float, split: tuple[float, float, float], uses_synthesis: bool,
                  uses_helpers: bool) -> dict[str, float]:
    """A fixed split of ε into synthesis, helper-state and memory shares, with unused shares handed to
    the others. Our own acceptance no longer uses shares (decision 37); this serves only the exports
    to estimators that need one T count and their own budget fields."""
    s_syn, s_help, s_mem = split
    used = {"synthesis": s_syn if uses_synthesis else 0.0,
            "helper": s_help if uses_helpers else 0.0,
            "memory": s_mem}
    total = sum(used.values())
    return {k: eps * v / total for k, v in used.items()}


def synthesis_totals(model: ModelConfig, has_rotations: bool) -> list[float]:
    """The synthesis totals P_syn to scan (decision 48): a few shares of ε when the circuit has
    rotations to synthesise, none otherwise."""
    if not has_rotations:
        return [0.0]
    return [model.error_budget * x for x in model.scan_synthesis_share]


def point_floors(lc: LoweredCircuit, hw: HardwareModel, model: ModelConfig, d: int, F_T: int, F_Y: int,
                 factory: FactoryChoice | None, decoder: DecoderModel, cache: dict) -> tuple[int, float]:
    """Floors known before scheduling (decision 60): (qubits, runtime).

    Qubits: the most data patches live at once, plus the largest phase of one factory (its top-level
    unit: every state made passes through it) when the circuit has T gates and its patches are
    measured at the end (data is then at its peak while factories work).
    Runtime: the scheduler's own lower bound, max(critical path, T count ÷ supply rate, reaction depth
    × t_reaction), with counts that cannot exceed the schedule's (S corrections left out, every tile
    counted as holding Y units), and the factory's lead time: the first state cannot exist before an
    empty factory has made it, and the last of ``ceil(N_T / F_T)`` rounds of production follows it.
    With drawn factory output the supply terms are left out: a lucky run beats the mean."""
    ion = ions_per_patch(d)
    routed = model.route_model == "routed"
    n_T, n_S = lc.counts["T"], lc.counts["S"]
    des_T = factory.design(d) if (F_T and factory is not None and n_T) else None
    key = (id(lc), "peak")
    if key not in cache:
        cache[key] = peak_live_data(lc.ops)
    q = cache[key] * ion
    if des_T is not None and model.measure_all_at_end:
        q += max(sum(ph.patch_ions) + ph.inputs * ph.input_ions for ph in des_T.phases)
    tiles = 1
    if routed:
        tiles = lc.n_patches if hw.G == "max" else int(hw.G)
    F_T_tot = F_T if (model.F_T_total or not routed) else F_T * tiles
    F_Y_tot = F_Y * tiles
    if model.zone_residency:
        t_min = hw.gate_time() - hw.t_cool
    else:
        t_min = hw.gate_time() + route_time(hw, d, 1) if routed else hw.min_visit_time(d)
    random_T = model.factory_output == "random"
    key = (id(lc), d, F_T_tot, F_Y_tot, des_T.name if des_T else "", t_min)
    if key not in cache:
        lb = _lower_bounds(lc.ops, hw, d, 0 if random_T else n_T, n_S if F_Y_tot else 0, F_T_tot, F_Y_tot,
                           des_T.cycle if des_T else float("inf"), YStateSupply(hw).design(d).cycle if F_Y else float("inf"),
                           decoder.t_reaction(d, model.k), t_min=t_min)
        bound = lb["bound"]
        if des_T is not None and not random_T and F_T_tot:
            bound = max(bound, (des_T.lead + (math.ceil(n_T / F_T_tot) - 1) * des_T.cycle) * t_min)
        cache[key] = bound
    return q, cache[key]


def error_floor(lc: LoweredCircuit, hw: HardwareModel, d: int, factory: FactoryChoice | None,
                cache: dict) -> float:
    """A floor on ``P_mem + P_T`` known before scheduling (decision 60). A patch runs at most one
    operation per sweep and gets a round every sweep, so it has at least one round per operation after
    its first, each with at least ``p_L`` at ``p_2q`` (no waiting, no CNOT penalty); every magic state
    carries at least its factory's best output error."""
    key = (id(lc), "rounds")
    if key not in cache:
        per_patch: dict[int, int] = {}
        for op in lc.ops:
            for p in op.patches:
                per_patch[p] = per_patch.get(p, 0) + 1
        cache[key] = sum(max(0, n - 1) for n in per_patch.values())
    floor = cache[key] * p_logical(hw.p_2q, d, hw.A, hw.p_th)
    if factory is not None and lc.counts["T"]:
        floor += lc.counts["T"] * factory.design(d).p_out_nom
    return floor


def tile_counts(model: ModelConfig, hw_cfg: HardwareConfig, hw: HardwareModel) -> list:
    """Tile counts to try (decision 55): the model's ``scan.tiles``; else the layout variant that was
    asked for; else 1, 4, 16 and max on a generation file, and the file's own G otherwise."""
    if model.route_model != "routed":
        return [hw.G]
    if model.scan_tiles:
        return list(model.scan_tiles)
    if hw_cfg.name != (hw_cfg.base_name or hw_cfg.name):
        return [hw.G]
    return list(DEFAULT_TILES) if hw_cfg.generation is not None else [hw.G]


def estimate(circ: Circuit, hw_cfg: HardwareConfig, model: ModelConfig,
             record_trace: bool = False, progress=None) -> EstimateResult:
    hw0 = HardwareModel.from_config(hw_cfg)
    eps = model.error_budget
    choices = factory_choices(model.factory, hw0)
    syn_values = synthesis_totals(model, count_synthesised_rotations(circ) > 0)
    routed = model.route_model == "routed"
    G_values = tile_counts(model, hw_cfg, hw0)
    decoder = DecoderModel.from_hardware(hw0)

    # Lower once per synthesis total: it fixes the T gates per rotation.
    lowered: list[tuple[float, LoweredCircuit]] = []
    for P_syn in syn_values:
        lowered.append((P_syn, lower(circ, P_syn, model.rotation_synthesis, model.measure_all_at_end)))

    # The points to schedule, and the designs pruned before scheduling (decision 45).
    todo: list[tuple] = []
    points: list[PointResult] = []
    n_pruned = n_over = n_zone = 0
    cache: dict = {}
    for P_syn, lc in lowered:
        needs_T = lc.counts["T"] > 0
        needs_Y = needs_T or lc.counts["S"] > 0
        F_T_values = model.scan_F_T if needs_T else (0,)
        F_Y_values = model.scan_F_Y if needs_Y else (0,)
        e_need = (eps - P_syn) / lc.counts["T"] if needs_T else float("inf")
        two_patch = needs_Y or lc.counts["CNOT"] > 0
        for d in model.scan_d:
            if model.skip_dominated and two_patch and 2 * ions_per_patch(d) > hw0.S:
                # no schedule exists: counted, not scheduled (the schedulers give the same reason)
                n_zone += (len(G_values) * len(F_T_values) * len(F_Y_values)
                           * (len(choices) if needs_T else 1))
                continue
            if needs_T:
                designs = [c.design(d) for c in choices]
                keep, dropped = prune_designs(designs, e_need)
                for i, why in dropped.items():
                    n_pruned += 1
                    points.append(PointResult(d, 0, 0, accepted=False, reasons=[why],
                                              factory_design=choices[i].name, P_syn=P_syn,
                                              t_per_rotation=lc.t_per_rotation))
                kept = [choices[i] for i in keep]
            else:
                kept = [choices[0]]
            for g_rank, G in enumerate(G_values):
                hw = hw0 if G == hw0.G else replace(hw0, G=G)
                # placements (decision 57): distributed, or centralized on n_F tiles that leave a data tile
                places: list[tuple[str, int]] = []
                for pl in (model.scan_placement if (routed and needs_T) else model.scan_placement[:1]):
                    if routed and needs_T and pl == "factory_tiles":
                        places += [(pl, ft) for ft in model.scan_factory_tiles if G == "max" or ft < int(G)]
                    else:
                        places.append((pl, 0))
                for fac in kept:
                    n_here = len(F_T_values) * len(F_Y_values) * len(places)
                    if model.skip_dominated and model.factory_output == "expected" and \
                            error_floor(lc, hw, d, fac if needs_T else None, cache) > (eps - P_syn) * (1 + 1e-9):
                        n_over += n_here            # over budget whatever the schedule: not scheduled
                        continue
                    for F_T in F_T_values:
                        for F_Y in F_Y_values:
                            q_floor, rt_floor = point_floors(lc, hw, model, d, F_T, F_Y, fac, decoder, cache)
                            for pl, ft in places:
                                todo.append((q_floor, F_T, rt_floor, g_rank, len(todo),
                                             (lc, hw, d, F_T, F_Y, P_syn, ft, fac, pl)))

    # Cheapest first (decision 60): good points are found early and let later ones be skipped.
    skip = model.skip_dominated and not record_trace
    if skip:
        todo.sort(key=lambda x: x[:5])
    best: list[tuple[int, float]] = []          # accepted (qubits, runtime), none beating another
    accepted_at: set = set()                    # choices already accepted at a smaller distance
    hopeless: dict = {}                         # design and placement -> (d, F_T, F_Y) whose check cannot pass
    n_skipped = n_scheduled = n_hopeless = 0
    for i, (q_floor, _, rt_floor, _, _, (lc, hw, d, F_T, F_Y, P_syn, ft, fac, pl)) in enumerate(todo, start=1):
        choice = (id(lc), hw.G, F_T, F_Y, ft, id(fac), pl)
        crowd = (id(lc), hw.G, ft, id(fac), pl)
        if skip and any(d >= d0 and F_T >= f0 and F_Y >= y0 for d0, f0, y0 in hopeless.get(crowd, ())):
            # the same design and placement already failed its check with no more patches than this:
            # a larger distance or more units only lengthen the sweeps and make its inputs poorer
            n_hopeless += 1
        elif skip and (choice in accepted_at or any(q <= q_floor and rt <= rt_floor for q, rt in best)):
            n_skipped += 1
        else:
            pr = evaluate_point(lc, hw, model, d, F_T, F_Y, P_syn, record_trace,
                                factory_tiles=ft, factory=fac, placement=pl if routed else None)
            pr.floors = {"qubits": q_floor, "runtime": rt_floor}
            n_scheduled += 1
            points.append(pr)
            if pr.reasons and pr.reasons[0].startswith("factory check cannot pass"):
                hopeless.setdefault(crowd, []).append((d, F_T, F_Y))
            if pr.accepted:
                accepted_at.add(choice)
                if pr.physical_qubits < q_floor or pr.runtime < rt_floor * (1 - 1e-9):
                    pr.accepted = False
                    pr.reasons.append("INTERNAL: scheduled point below its floors (bug)")
                elif any(q <= pr.physical_qubits and rt * (1 + TIE_RUNTIME) < pr.runtime for q, rt in best):
                    pr.qubit_profile = []       # clearly off the frontier: its profile is not kept
                else:
                    best = [(q, rt) for q, rt in best
                            if not (pr.physical_qubits <= q and pr.runtime <= rt)] + [(pr.physical_qubits, pr.runtime)]
            if not pr.accepted:
                pr.qubit_profile = []
        if progress:
            progress(i, len(todo))
    front = pareto(points)
    on_front = {id(p) for p in front}
    for p in points:
        if id(p) not in on_front:
            p.qubit_profile = []
    if not record_trace:
        for p in points:
            if p.schedule is not None:
                p.schedule.sweeps = []
                p.schedule.visits = []
    for p in front:
        p.blueprint["generation"] = hw_cfg.generation
    lc0 = lowered[0][1]
    return EstimateResult(
        circuit=circ.name, hardware=hw_cfg.name, model=model.name,
        lowered_counts=dict(lc0.counts), n_patches=lc0.n_patches, n_rotations=lc0.n_rotations,
        t_per_rotation=lc0.t_per_rotation,
        budget={"total": eps, "synthesis": [P for P, _ in lowered]},
        points=points, frontier=front,
        hardware_base=hw_cfg.base_name or hw_cfg.name, G=hw_cfg.G, crystal_ions=hw_cfg.crystal_ions,
        route_model=model.route_model, generation=hw_cfg.generation,
        error_values=hw_cfg.fits or "assumed", round_interval=model.round_interval,
        n_scheduled=n_scheduled, n_skipped=n_skipped, n_pruned=n_pruned, n_over_budget_floor=n_over,
        n_zone_too_small=n_zone, n_hopeless=n_hopeless,
    )
