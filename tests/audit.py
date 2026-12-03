"""An independent auditor of recorded schedules (v1.8, L3; docs/testing.md).

It replays a traced schedule (``record_trace=True``) and checks the physical rules, sharing no code with
the schedulers: it reads only the lowered circuit, plain hardware numbers and the trace (sweep and visit
records), and recomputes what it needs (the logical error formula included) on its own. A bug in a
scheduler cannot hide in that scheduler's own bookkeeping here.

Rules checked (``Audit.violations`` returns one line per breach):

    zone        no visit holds more than S ions
    rounds      a data patch gets at most one round per sweep
    ops         every logical operation runs exactly once; S corrections aside, nothing else runs
    meetings    an operation's patches are all in the visit that runs it
    chains      each patch's operations run in its chain's order, at most one per sweep
    deps        an operation runs in a later sweep than everything it depends on
    presence    every sweep: a live data patch gets a round in every sweep from its INIT to its
                measurement; tuned (decision 71): it skips only while the time since its last round is
                below tau*, never in the k sweeps after a T gadget, and with refresh a gate never runs on
                it in the sweep after it skipped
    window      after a T gadget on a patch, nothing that fails to commute with S runs on that patch
                before k sweeps have passed (decision 14)
    timing      visits (cycles, on the tiled chip) fill each sweep back to back, sweeps follow each other,
                and the run ends with the last sweep (tiled: no earlier)
    supply      magic states consumed = T gadgets; Y states consumed = S gates + S corrections
    memory      P_mem and its active part, recomputed round by round from the trace (decision 35: idle
                time from the end of a patch's previous round to the start of its visit; simulated tuned
                runs: the table's ratio, floored at 1; erasures: A times the factor)
"""

from __future__ import annotations

import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass

TWO_PATCH = {"CNOT", "T", "S", "S_CORR"}
DATA = re.compile(r"^D(\d+)$")
OP = re.compile(r"^([A-Z_]+)\((.*)\)$")


def p_logical(p: float, d: int, A: float, p_th: float) -> float:
    return min(0.5, A * (p / p_th) ** ((d + 1) / 2))


def blocks_s(kind: str, patches: tuple, p: int) -> bool:
    """Does this operation fail to commute with an S on patch p (so must wait for the decoder)?"""
    return kind in ("H", "MEAS_X") or (kind == "CNOT" and p == patches[1])


def parse_op(text: str) -> tuple[str, tuple[int, ...]]:
    m = OP.match(text)
    kind, args = m.group(1), m.group(2)
    return kind, tuple(int(a[1:]) for a in args.split(",") if a)


def ratio(waits, ratios, g: float) -> float:
    """The simulated ratio after a gap g: linear between waits, the end values outside, never below 1."""
    if g <= waits[0]:
        return max(1.0, ratios[0])
    for (w0, r0), (w1, r1) in zip(zip(waits, ratios), zip(waits[1:], ratios[1:])):
        if g <= w1:
            return max(1.0, r0 + (r1 - r0) * (g - w0) / (w1 - w0))
    return max(1.0, ratios[-1])


@dataclass
class Physics:
    """The plain numbers the audit needs, written out by the test (not taken from the schedulers)."""
    S: float
    p_2q: float
    T2: float
    A: float                       # already times the erasure factor at this distance, if any
    p_th: float
    alpha_th: float
    k: int
    tuned: bool = False
    tau: float = 0.0               # tau* (0: every sweep)
    refresh: bool = True
    waits: tuple | None = None     # simulated table at this distance (tuned with fits)
    ratios: tuple | None = None
    tiled: bool = False


class Audit:
    def __init__(self, lc, phys: Physics, d: int, result, tol: float = 1e-9):
        self.lc, self.ph, self.d, self.r, self.tol = lc, phys, d, result, tol
        self.out: list[str] = []
        self.visits_by_sweep: dict[int, list] = defaultdict(list)
        for v in result.visits:
            self.visits_by_sweep[v.sweep].append(v)
        self.sweeps = {s.index: s for s in result.sweeps}

    def bad(self, rule: str, text: str) -> None:
        self.out.append(f"{rule}: {text}")

    # ---- the rules -----------------------------------------------------------------------------------

    def violations(self) -> list[str]:
        if not self.r.feasible:
            return []
        if not self.lc.ops:                     # nothing to run: no sweeps, no time
            if self.r.n_sweeps or self.r.runtime:
                self.bad("timing", f"an empty circuit took {self.r.n_sweeps} sweeps, {self.r.runtime:g} s")
            return self.out
        if not self.r.sweeps:
            self.bad("trace", "no sweep records: run with record_trace=True")
            return self.out
        self.zone_and_rounds()
        occ = self.ops_and_meetings()
        self.chains_and_deps(occ)
        self.presence_and_window(occ)
        self.timing()
        self.supply(occ)
        self.memory()
        return self.out

    def zone_and_rounds(self) -> None:
        for s, vs in self.visits_by_sweep.items():
            seen = Counter()
            for v in vs:
                if v.ions > self.ph.S * (1 + self.tol):
                    self.bad("zone", f"sweep {s} visit {v.index}: {v.ions} ions > S = {self.ph.S:g}")
                for lab in v.items:
                    m = DATA.match(lab)
                    if m:
                        seen[int(m.group(1))] += 1
            for p, n in seen.items():
                if n > 1:
                    self.bad("rounds", f"sweep {s}: patch D{p} gets {n} rounds")

    def ops_and_meetings(self):
        """[(sweep, kind, patches)] in run order; checks the multiset and the meetings."""
        occ = []
        for s in sorted(self.visits_by_sweep):
            for v in sorted(self.visits_by_sweep[s], key=lambda v: (v.index, v.tile)):
                present = {int(DATA.match(x).group(1)) for x in v.items if DATA.match(x)}
                for text in v.ops:
                    kind, patches = parse_op(text)
                    if not set(patches) <= present:
                        self.bad("meetings", f"sweep {s}: {text} runs without all its patches in the visit")
                    occ.append((s, kind, patches))
        ran = Counter((k, p) for _, k, p in occ if k != "S_CORR")
        want = Counter((op.kind, op.patches) for op in self.lc.ops)
        if ran != want:
            extra, missing = ran - want, want - ran
            self.bad("ops", f"ran but not in the circuit: {dict(extra)}; in the circuit but never ran: {dict(missing)}")
        return occ

    def chains_and_deps(self, occ) -> None:
        by_patch = defaultdict(list)
        for s, kind, patches in occ:
            if kind == "S_CORR":
                continue
            for p in patches:
                by_patch[p].append((s, kind, patches))
        sweep_of: dict[int, int] = {}
        for p in sorted({p for op in self.lc.ops for p in op.patches}):
            chain = [op for op in self.lc.ops if p in op.patches]
            got = by_patch.get(p, [])
            if [(k, pp) for _, k, pp in got] != [(op.kind, op.patches) for op in chain]:
                self.bad("chains", f"patch D{p}: operations out of chain order")
                continue
            sw = [s for s, _, _ in got]
            if any(b <= a for a, b in zip(sw, sw[1:])):
                self.bad("chains", f"patch D{p}: two operations in one sweep, or out of order")
            for op, s in zip(chain, sw):
                sweep_of.setdefault(op.id, s)
        for op in self.lc.ops:
            for dep in op.deps:
                if op.id in sweep_of and dep in sweep_of and sweep_of[op.id] <= sweep_of[dep]:
                    self.bad("deps", f"op {op.id} ({op.kind}) runs in sweep {sweep_of[op.id]}, not after "
                                     f"op {dep} (sweep {sweep_of[dep]})")

    def presence_and_window(self, occ) -> None:
        present = defaultdict(set)              # sweep -> data patches with a round
        end_at: dict[tuple, float] = {}         # (sweep, patch) -> end of its round
        for s, vs in self.visits_by_sweep.items():
            for v in vs:
                for x in v.items:
                    m = DATA.match(x)
                    if m:
                        present[s].add(int(m.group(1)))
                        end_at[s, int(m.group(1))] = v.start + v.duration
        born, gone, t_ops, ops_on = {}, {}, defaultdict(list), defaultdict(list)
        for s, kind, patches in occ:
            for p in patches:
                ops_on[p].append((s, kind, patches))
            if kind == "INIT":
                born[patches[0]] = s
            elif kind in ("MEAS_Z", "MEAS_X"):
                gone[patches[0]] = s
            elif kind == "T":
                t_ops[patches[0]].append(s)
        last_sweep = max(self.sweeps)
        k = self.ph.k
        for p, s0 in born.items():
            s1 = gone.get(p, last_sweep)
            last_end = None
            for s in range(s0, s1 + 1):
                if p in present[s]:
                    last_end = end_at[s, p]
                    continue
                if not self.ph.tuned:
                    self.bad("presence", f"D{p} has no round in sweep {s} (live from {s0} to {s1})")
                    continue
                g = self.sweeps[s].start - last_end if last_end is not None else math.inf
                if not g < self.ph.tau * (1 + 1e-9):
                    self.bad("presence", f"D{p} skipped sweep {s} with gap {g:.3g} s >= tau* {self.ph.tau:.3g} s")
                if any(t < s < t + k for t in t_ops[p]):
                    self.bad("presence", f"D{p} skipped sweep {s} inside the decoder window of a T gadget")
            if self.ph.tuned and self.ph.refresh:
                for s, kind, patches in ops_on[p]:
                    if kind not in ("INIT", "S_CORR") and s - 1 >= s0 and p not in present[s - 1]:
                        self.bad("presence", f"{kind} on D{p} in sweep {s} right after D{p} skipped (refresh)")
            for t in t_ops[p]:
                for s, kind, patches in ops_on[p]:
                    if s > t and blocks_s(kind, patches, p) and s < t + k:
                        self.bad("window", f"{kind} on D{p} in sweep {s}, within {k} sweeps of the T gadget in sweep {t}")

    def timing(self) -> None:
        idx = sorted(self.sweeps)
        prev_end = 0.0
        for i in idx:
            sw = self.sweeps[i]
            if not math.isclose(sw.start, prev_end, rel_tol=1e-9, abs_tol=1e-12):
                self.bad("timing", f"sweep {i} starts at {sw.start:.9g}, the previous ended at {prev_end:.9g}")
            vs = self.visits_by_sweep.get(i, [])
            if vs:
                cycles = {}
                for v in vs:
                    cycles.setdefault((v.index, v.start), v.duration)
                    if self.ph.tiled and cycles[v.index, v.start] != v.duration:
                        self.bad("timing", f"sweep {i}: visits of one cycle with different durations")
                t = sw.start
                for (ci, start), dur in sorted(cycles.items(), key=lambda kv: kv[0][1]):
                    if not math.isclose(start, t, rel_tol=1e-9, abs_tol=1e-12):
                        self.bad("timing", f"sweep {i}: visit/cycle {ci} starts at {start:.9g}, expected {t:.9g}")
                    t = start + dur
                if not math.isclose(t - sw.start, sw.duration, rel_tol=1e-9, abs_tol=1e-12):
                    self.bad("timing", f"sweep {i}: visits last {t - sw.start:.9g}, the sweep {sw.duration:.9g}")
            elif not (self.ph.tuned and sw.duration > 0):
                self.bad("timing", f"sweep {i} has no visits")
            prev_end = sw.start + sw.duration
        if self.ph.tiled:
            if self.r.runtime < prev_end * (1 - 1e-12):
                self.bad("timing", f"runtime {self.r.runtime:.9g} ends before the last sweep {prev_end:.9g}")
        elif not math.isclose(self.r.runtime, prev_end, rel_tol=1e-9):
            self.bad("timing", f"runtime {self.r.runtime:.9g}, sweeps end at {prev_end:.9g}")

    def supply(self, occ) -> None:
        n_T = sum(1 for _, k, _ in occ if k == "T")
        n_Y = sum(1 for _, k, _ in occ if k in ("S", "S_CORR"))
        got_T = sum(s.T_consumed for s in self.r.sweeps)
        got_Y = sum(s.Y_consumed for s in self.r.sweeps)
        if got_T != n_T:
            self.bad("supply", f"{got_T} magic states consumed for {n_T} T gadgets")
        if got_Y != n_Y:
            self.bad("supply", f"{got_Y} Y states consumed for {n_Y} S gates and corrections")

    def memory(self) -> None:
        ph, d = self.ph, self.d
        pth0, pth1 = ph.p_th, ph.p_th / (1 + ph.alpha_th)
        last_end: dict[int, float] = {}
        P = Pa = 0.0
        visits = sorted(self.r.visits, key=lambda v: (v.sweep, v.start, v.tile))
        for v in visits:
            cn = set()
            for text in v.ops:
                kind, patches = parse_op(text)
                if kind in TWO_PATCH:
                    cn.update(patches)
            for x in v.items:
                m = DATA.match(x)
                if not m:
                    continue
                p = int(m.group(1))
                idle = v.start - last_end.get(p, v.start)
                pth = pth1 if p in cn else pth0
                if ph.waits is not None:
                    P += p_logical(ph.p_2q, d, ph.A, pth) * ratio(ph.waits, ph.ratios, idle)
                else:
                    P += p_logical(ph.p_2q + (idle / ph.T2 if idle > 0 else 0.0), d, ph.A, pth)
                Pa += p_logical(ph.p_2q, d, ph.A, pth)
                last_end[p] = v.start + v.duration
        if not math.isclose(P, self.r.P_mem, rel_tol=1e-7, abs_tol=1e-15):
            self.bad("memory", f"P_mem recomputed {P:.10g}, scheduler {self.r.P_mem:.10g}")
        if not math.isclose(Pa, self.r.P_mem_active, rel_tol=1e-7, abs_tol=1e-15):
            self.bad("memory", f"active P_mem recomputed {Pa:.10g}, scheduler {self.r.P_mem_active:.10g}")
