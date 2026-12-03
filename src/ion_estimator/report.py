"""Writing results (decisions 61-63).

A single estimate (``to_json``): one JSON file with the frontier and every scheduled point.
A batch job (``write_job``): the frontier in full, with each point's qubit profile, in
``frontier/<circuit>/<hardware>.json``, and one compact row per scheduled point in ``points/<job>.csv``
(collected into ``points.csv.gz`` by ``scripts/summarize_runs.py``). Skipped points are counted only.
"""

from __future__ import annotations

import csv
import json
import re
from collections import Counter
from dataclasses import asdict
from pathlib import Path

from .solver import EstimateResult, PointResult


def _fmt_time(t: float) -> str:
    if t >= 1:
        return f"{t:.3g} s"
    if t >= 1e-3:
        return f"{t * 1e3:.3g} ms"
    return f"{t * 1e6:.3g} µs"


def _shares(s: dict[str, float]) -> str:
    return ", ".join(f"{k} {v:.0%}" for k, v in s.items() if v >= 0.005) or "-"


def point_to_dict(p: PointResult, include_trace: bool = False) -> dict:
    out = asdict(p)
    sched = out.pop("schedule", None)
    if include_trace and sched is not None:
        out["trace"] = {"sweeps": sched["sweeps"], "visits": sched["visits"]}
    return out


def reason_key(reason: str) -> str:
    """A rejection reason without its per-point numbers."""
    return reason.split(":", 1)[0]


def point_counts(res: EstimateResult) -> dict:
    """Points of one circuit × hardware file: scheduled, skipped, accepted, and rejected by reason."""
    rejected = Counter(reason_key(p.reasons[0]) for p in res.points if not p.accepted and p.reasons)
    if res.n_zone_too_small:
        rejected["zone too small for two patches (not scheduled)"] += res.n_zone_too_small
    if res.n_hopeless:
        rejected["factory check cannot pass (not scheduled)"] += res.n_hopeless
    if res.n_over_budget_floor:
        rejected["error over budget (floor, not scheduled)"] += res.n_over_budget_floor
    return {"scheduled": res.n_scheduled, "skipped": res.n_skipped, "designs_pruned": res.n_pruned,
            "accepted": sum(p.accepted for p in res.points), "frontier": len(res.frontier),
            "rejected": dict(rejected.most_common())}


def header(res: EstimateResult) -> dict:
    return {
        "circuit": res.circuit, "hardware": res.hardware, "hardware_base": res.hardware_base,
        "generation": res.generation, "model": res.model, "error_values": res.error_values,
        "round_interval": res.round_interval,
        "crystal_ions": res.crystal_ions if res.crystal_ions is not None else "patch",
        "route_model": res.route_model,
        "lowered_counts": res.lowered_counts, "n_patches": res.n_patches,
        "n_rotations_synthesised": res.n_rotations, "error_budget": res.budget,
        "points": point_counts(res),
    }


POINT_COLUMNS = ("circuit", "hardware", "generation", "model", "d", "tiles", "placement", "n_F", "F_T", "F_Y",
                 "factory_design", "P_syn", "accepted", "on_frontier", "reason", "peak_qubits", "avg_qubits",
                 "chip_places", "zone_ions_used", "runtime_s", "qubit_floor", "runtime_floor_s", "P_fail",
                 "P_mem", "P_T", "P_Y", "transport_share", "zone_share", "factory_share", "reaction_share",
                 "n_sweeps", "n_T", "round_interval", "rounds_skipped", "visits_saved",
                 "expected_losses", "runtime_max_s", "reservoir_ions")


def point_row(res: EstimateResult, p: PointResult, on_frontier: bool) -> dict:
    """One scheduled point as a compact row (decision 63)."""
    bp, bn = p.blueprint, p.bottleneck_shares
    return {
        "circuit": res.circuit, "hardware": res.hardware,
        "generation": "" if res.generation is None else res.generation, "model": res.model,
        "d": p.d, "tiles": bp.get("tiles", ""), "placement": p.placement, "n_F": bp.get("n_F", p.factory_tiles),
        "F_T": bp.get("F_T_total", p.F_T), "F_Y": p.F_Y, "factory_design": p.factory_design,
        "P_syn": f"{p.P_syn:.4g}", "accepted": int(p.accepted), "on_frontier": int(on_frontier),
        "reason": reason_key(p.reasons[0]) if p.reasons else "",
        "peak_qubits": p.physical_qubits, "avg_qubits": f"{p.avg_qubits:.1f}", "chip_places": p.chip_places,
        "zone_ions_used": bp.get("zone_ions_used", ""), "runtime_s": f"{p.runtime:.6g}",
        "qubit_floor": p.floors.get("qubits", ""), "runtime_floor_s": f"{p.floors.get('runtime', 0.0):.6g}",
        "P_fail": f"{p.P_fail:.4g}", "P_mem": f"{p.P_mem:.4g}", "P_T": f"{p.P_T:.4g}", "P_Y": f"{p.P_Y:.4g}",
        "transport_share": f"{p.transport_share:.3f}", "zone_share": f"{bn.get('zone', 0.0):.3f}",
        "factory_share": f"{bn.get('factory', 0.0):.3f}", "reaction_share": f"{bn.get('reaction', 0.0):.3f}",
        "n_sweeps": p.n_sweeps, "n_T": p.n_T, "round_interval": res.round_interval,
        "rounds_skipped": p.interval.get("rounds_skipped", ""), "visits_saved": p.interval.get("visits_saved", ""),
        "expected_losses": f"{p.loss['expected_losses']:.4g}" if p.loss else "",
        "runtime_max_s": f"{p.loss['runtime_max']:.6g}" if p.loss else "",
        "reservoir_ions": p.loss.get("reservoir_ions", "") if p.loss else "",
    }


def frontier_point(p: PointResult, include_trace: bool = False) -> dict:
    """A frontier point in full (decision 61): every figure, the blueprint and the qubit profile."""
    out = point_to_dict(p, include_trace)
    out["peak_qubits"] = p.physical_qubits
    out["qubit_profile"] = {"columns": ["start_s", "data", "factory", "y_units", "stock"], "segments": p.qubit_profile}
    return out


def write_job(res: EstimateResult, run_dir: str | Path, job: str, frontier_name: str | None = None) -> Path:
    """A batch job's outputs (decision 63). Returns the frontier file."""
    run_dir = Path(run_dir)
    circuit = re.sub(r"[^A-Za-z0-9_.=-]", "_", job.split("__")[0])
    fpath = run_dir / "frontier" / circuit / f"{frontier_name or res.hardware}.json"
    fpath.parent.mkdir(parents=True, exist_ok=True)
    data = header(res)
    data["job"] = job
    data["frontier"] = [frontier_point(p) for p in res.frontier]
    text = json.dumps(data, indent=1, ensure_ascii=False)
    text = re.sub(r"\[\s*(-?[0-9.e+-]+),\s*(-?[0-9.e+-]+),\s*(-?[0-9.e+-]+),\s*(-?[0-9.e+-]+),\s*(-?[0-9.e+-]+)\s*\]",
                  r"[\1, \2, \3, \4, \5]", text)
    fpath.write_text(text + "\n", encoding="utf-8")
    ppath = run_dir / "points" / f"{job}.csv"
    ppath.parent.mkdir(parents=True, exist_ok=True)
    on_front = {id(p) for p in res.frontier}
    with open(ppath, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(POINT_COLUMNS))
        w.writeheader()
        for p in res.points:
            if p.floors:                    # scheduled points; designs pruned before scheduling are counted
                w.writerow(point_row(res, p, id(p) in on_front))
    return fpath


def to_json(res: EstimateResult, path: str | Path, include_trace: bool = False) -> None:
    data = {
        "circuit": res.circuit,
        "hardware": res.hardware,
        "hardware_base": res.hardware_base,
        "layout_variant": {"G": res.G, "crystal_ions": res.crystal_ions if res.crystal_ions is not None else "patch",
                           "route_model": res.route_model},
        "model": res.model,
        "generation": res.generation,
        "error_values": res.error_values,
        "round_interval": res.round_interval,
        "points": point_counts(res),
        "lowered_counts": res.lowered_counts,
        "n_patches": res.n_patches,
        "n_rotations_synthesised": res.n_rotations,
        "t_per_rotation": res.t_per_rotation,
        "error_budget": res.budget,
        "frontier": [point_to_dict(p, include_trace) for p in res.frontier],
        "all_points": [point_to_dict(p) for p in res.points],
    }
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2, default=str)


def summary_text(res: EstimateResult) -> str:
    lines = [
        f"Circuit {res.circuit} on {res.hardware} (model: {res.model})",
        f"  error values: {res.error_values}",
        f"  round interval: {res.round_interval}",
        f"  logical ops: " + ", ".join(f"{k} {v}" for k, v in sorted(res.lowered_counts.items())),
        f"  rotations synthesised: {res.n_rotations}"
        + (f" (synthesis totals scanned: {', '.join(f'{x:.2g}' for x in res.budget['synthesis'])})"
           if res.n_rotations else ""),
        f"  layout: G = {res.G}, crystal_ions = {res.crystal_ions if res.crystal_ions is not None else 'whole patch'}, "
        f"route model = {res.route_model}",
        "",
    ]
    acc = [p for p in res.points if p.accepted]
    lines.append(f"Points: {res.n_scheduled} scheduled, {res.n_skipped} skipped (cannot reach the frontier), "
                 f"{res.n_over_budget_floor} over budget before scheduling, {res.n_pruned} designs pruned, "
                 f"{len(acc)} accepted, {len(res.frontier)} on the frontier")
    if not res.frontier:
        reasons: dict[str, int] = {}
        for p in res.points:
            for r in p.reasons:
                key = r.split(":", 1)[0]    # drop the per-point numbers
                reasons[key] = reasons.get(key, 0) + 1
        lines.append("No accepted point. Rejection reasons (points can have several):")
        for r, n in sorted(reasons.items(), key=lambda x: -x[1]):
            lines.append(f"  {n:4d} × {r}")
        if res.n_zone_too_small:
            lines.append(f"  {res.n_zone_too_small:4d} × zone too small for two patches (not scheduled)")
        if res.n_over_budget_floor:
            lines.append(f"  {res.n_over_budget_floor:4d} × error over budget whatever the schedule (not scheduled)")
        lines.append("Per-point values are in the JSON file (all_points).")
        return "\n".join(lines)
    lines.append("")
    hdr = (f"{'d':>3} {'F_T':>4} {'F_Y':>4} {'qubits':>8} {'average':>8} {'chip':>8} {'runtime':>10} {'bound':>10} "
           f"{'P_fail':>9}  factory design; bottleneck shares / error shares")
    lines.append(hdr)
    lines.append("-" * len(hdr))
    for p in res.frontier:
        lines.append(
            f"{p.d:>3} {p.F_T:>4} {p.F_Y:>4} {p.physical_qubits:>8} {p.avg_qubits:>8.0f} {p.chip_places:>8} {_fmt_time(p.runtime):>10} "
            f"{_fmt_time(p.lower_bound['bound']):>10} {p.P_fail:>9.2e}  "
            f"{p.factory_design or '-'}; [{_shares(p.bottleneck_shares)}] / [{_shares(p.error_shares)}]")
    lines.append("")
    lines.append("Blueprint per frontier point (decision 49): zone, tiles, factory, T per rotation")
    for p in res.frontier:
        bp = p.blueprint
        lines.append(f"  d={p.d}: zone {bp['zone_ions']} ions ({bp['zone_patches']} patches per visit, fullest visit "
                     f"{bp['zone_ions_used']} ions), {bp['tiles']} tile(s), {p.F_T} x {bp['factory_design'] or 'no factory'}, "
                     f"{p.F_Y} Y unit(s)" + (f", {p.t_per_rotation} T per rotation (P_syn {p.P_syn:.2g})" if p.P_syn else ""))
    lines.append("qubits = peak physical qubits (most ions holding patches at once); average = live ions weighted by "
                 "time; chip = trap places (zones and storage), reported, not optimized.")
    best = res.frontier[0]
    if res.route_model == "routed":
        lines.append("")
        lines.append("Tiled chip, per frontier point: tiles used (data / factory / idle), transport share, CNOTs between tiles")
        for p in res.frontier:
            lay = p.layout
            lines.append(f"  d={p.d} F_T={p.F_T} F_Y={p.F_Y} {p.placement}" + (f" on {p.factory_tiles} factory tile(s)" if p.factory_tiles else "")
                         + f": G={lay.get('G')} ({lay.get('data_tiles')} / {lay.get('factory_tiles')} / {lay.get('idle_tiles', 0)}), "
                         f"transport {p.transport_share:.0%}, {p.n_cross_tile:g} between tiles, "
                         f"{lay.get('crystals_per_patch')} crystals per patch")
    if best.n_seeds > 1:
        lines.append(f"Random draws: {best.n_seeds} seeds per point; runtimes and errors are means.")
    lines += [
        "",
        f"Smallest frontier point (d={best.d}, F_T={best.F_T}, F_Y={best.F_Y}):",
        f"  qubits: {best.physical_qubits} = " + ", ".join(f"{k} {v}" for k, v in best.qubit_breakdown.items()),
        f"  sweeps: {best.n_sweeps}, t_sweep {_fmt_time(best.t_sweep_range[0])}–{_fmt_time(best.t_sweep_range[1])}, "
        f"mean p_eff {best.mean_p_eff:.3g}, t_reaction {_fmt_time(best.t_reaction)}",
        f"  P_mem {best.P_mem:.2e} (idle {best.P_mem_idle:.2e}, active {best.P_mem_active:.2e}), "
        f"P_T {best.P_T:.2e}, P_Y {best.P_Y:.2e}, P_syn {best.P_syn:.2e}",
        f"  lower bound parts: " + ", ".join(f"{k} {_fmt_time(v)}" for k, v in best.lower_bound.items()),
    ]
    if best.n_seeds > 1:
        sp = best.runtime_spread
        lines.append(f"  runtime over seeds: min {_fmt_time(sp['min'])}, median {_fmt_time(sp['median'])}, "
                     f"p90 {_fmt_time(sp['p90'])}, max {_fmt_time(sp['max'])}")
    return "\n".join(lines)
