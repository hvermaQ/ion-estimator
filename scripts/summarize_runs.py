#!/usr/bin/env python3
"""Collect a batch run (runs/run_analyses.sh) into its summary outputs (decisions 61, 63).

    .venv/bin/python scripts/summarize_runs.py runs/results/<run folder>

Reads frontier/<circuit>/<hardware>.json and points/<job>.csv, and writes:

points.csv.gz                 one row per scheduled point of every job (points/ is then removed)
summary/frontier_points.csv   one row per frontier point: every reported figure and the blueprint
summary/jobs.csv              one row per circuit × hardware: points scheduled, skipped, rejected by
                              reason, and the smallest and fastest frontier points
summary/generations.csv/.md   circuit × generation: the first generation each circuit runs in, and the
                              smallest qubits and fastest runtime per generation
summary/README.md             what the files are, and the failed jobs if any

A batch made before v1.4 (results/*.json) is handed to summarize_runs_legacy.py.
"""

from __future__ import annotations

import csv
import gzip
import json
import shutil
import sys
from pathlib import Path


def _fmt_t(t: float) -> str:
    return f"{t:.3g} s" if t >= 1 else (f"{t * 1e3:.3g} ms" if t >= 1e-3 else f"{t * 1e6:.3g} µs")


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, restval="")
        w.writeheader()
        w.writerows(rows)


def collect_points(run: Path) -> int:
    """points/<job>.csv -> points.csv.gz (one header). Returns the number of rows."""
    files = sorted((run / "points").glob("*.csv")) if (run / "points").is_dir() else []
    if not files:
        return 0
    n = 0
    with gzip.open(run / "points.csv.gz", "wt", newline="", encoding="utf-8") as out:
        for i, f in enumerate(files):
            with open(f, encoding="utf-8") as fh:
                head = fh.readline()
                if i == 0:
                    out.write(head)
                for line in fh:
                    out.write(line)
                    n += 1
    shutil.rmtree(run / "points")
    return n


def frontier_row(data: dict, p: dict) -> dict:
    bp, bn, qb = p["blueprint"], p["bottleneck_shares"], p["qubit_breakdown"]
    return {
        "circuit": data["circuit"], "hardware": data["hardware"], "generation": data.get("generation"),
        "model": data["model"],
        "peak_qubits": p["physical_qubits"], "qubits_data": qb.get("data", 0), "qubits_factory": qb.get("factory", 0),
        "qubits_y_units": qb.get("y_units", 0), "qubits_stock": qb.get("stock", 0), "avg_qubits": round(p["avg_qubits"], 1),
        "chip_places": p["chip_places"], "runtime_s": p["runtime"],
        "runtime_std_s": p.get("runtime_spread", {}).get("std", ""),
        "P_fail": p["P_fail"], "P_mem": p["P_mem"], "P_T": p["P_T"], "P_Y": p["P_Y"], "P_syn": p["P_syn"],
        "d": p["d"], "tiles": bp.get("tiles"), "placement": bp.get("placement"), "n_F": bp.get("n_F"),
        "F_T": bp.get("F_T_total"), "F_Y_per_tile": p["F_Y"], "factory_design": p["factory_design"],
        "zone_ions": bp.get("zone_ions"), "zone_ions_used": bp.get("zone_ions_used"),
        "crystal_ions": bp.get("crystal_ions"),
        "share_zone": bn.get("zone", 0), "share_factory": bn.get("factory", 0),
        "share_reaction": bn.get("reaction", 0), "share_transport": p.get("transport_share", 0),
        "n_sweeps": p["n_sweeps"], "n_T": p["n_T"],
    }


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__)
        return 2
    run = Path(argv[1])
    if not (run / "frontier").is_dir() and (run / "results").is_dir():
        import summarize_runs_legacy
        return summarize_runs_legacy.main(argv)
    status = {}
    if (run / "status.txt").exists():
        for line in (run / "status.txt").read_text().splitlines():
            code, _, job = line.partition(" ")
            status[job] = int(code)
    n_points = collect_points(run)

    jobs, fronts = [], []
    for path in sorted((run / "frontier").glob("*/*.json")):
        data = json.loads(path.read_text())
        front, pts = data["frontier"], data["points"]
        fronts += [frontier_row(data, p) for p in front]
        row = {"circuit": data["circuit"], "hardware": data["hardware"], "generation": data.get("generation"),
               "model": data["model"], "error_values": data.get("error_values", "assumed"),
               "scheduled": pts["scheduled"], "skipped": pts["skipped"],
               "designs_pruned": pts["designs_pruned"], "accepted": pts["accepted"], "frontier_points": pts["frontier"],
               "rejected": "; ".join(f"{n} x {r}" for r, n in pts["rejected"].items())}
        if front:
            small, fast = front[0], front[-1]
            row.update(smallest_qubits=small["physical_qubits"], smallest_runtime_s=small["runtime"],
                       fastest_qubits=fast["physical_qubits"], fastest_runtime_s=fast["runtime"])
        jobs.append(row)

    out = run / "summary"
    out.mkdir(exist_ok=True)
    _write_csv(out / "frontier_points.csv", fronts)
    _write_csv(out / "jobs.csv", jobs)

    # circuit × generation (decision 61); files without a generation are listed by name
    def col(j: dict):
        return j["generation"] if j["generation"] is not None else j["hardware"]

    multi_model = len({j["model"] for j in jobs}) > 1
    cols = sorted({col(j) for j in jobs}, key=lambda c: (isinstance(c, str), c))
    label = lambda c: f"gen {c}" if isinstance(c, int) else str(c)        # noqa: E731
    table: dict[str, dict] = {}
    for j in jobs:
        key = j["circuit"] + (f" ({j['model']})" if multi_model else "")
        table.setdefault(key, {})[col(j)] = j
    gen_rows, md = [], [f"# {run.name}: circuits by hardware generation\n",
                        "Each cell: the smallest frontier point / the fastest frontier point "
                        "(peak physical qubits, runtime). – : no accepted point.\n",
                        "| circuit | first generation that runs | " + " | ".join(label(c) for c in cols) + " |",
                        "|---|---|" + "---|" * len(cols)]
    for key in sorted(table):
        runs_in = [c for c in cols if table[key].get(c, {}).get("frontier_points")]
        first = label(runs_in[0]) if runs_in else "none"
        cells, row = [], {"circuit": key, "first_generation": first}
        for c in cols:
            j = table[key].get(c)
            if j is None:
                cells.append("")
            elif not j["frontier_points"]:
                cells.append("–")
            else:
                cells.append(f"{j['smallest_qubits']} q, {_fmt_t(j['smallest_runtime_s'])} / "
                             f"{j['fastest_qubits']} q, {_fmt_t(j['fastest_runtime_s'])}")
                row[f"{label(c)} smallest qubits"] = j["smallest_qubits"]
                row[f"{label(c)} fastest runtime_s"] = j["fastest_runtime_s"]
        gen_rows.append(row)
        md.append(f"| {key} | {first} | " + " | ".join(cells) + " |")
    _write_csv(out / "generations.csv", gen_rows)
    (out / "generations.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    failed = sorted(job for job, code in status.items() if code != 0)
    readme = [f"# Batch summary: {run.name}\n",
              f"{len(jobs)} jobs (circuit × hardware file), {len(fronts)} frontier points, "
              f"{n_points or 'no new'} scheduled points collected, {len(failed)} failed jobs.\n",
              "- `generations.md` / `.csv`: per circuit, the first generation it runs in and the smallest and "
              "fastest frontier points per generation.",
              "- `frontier_points.csv`: every frontier point with its figures and blueprint. Qubits are peak "
              "physical qubits (ions holding patches at once); average qubits and chip size (trap places) "
              "are reported, not optimized. Coolant ions are not modelled.",
              "- `jobs.csv`: per job, points scheduled, skipped (could not reach the frontier) and rejected by reason.",
              "- `../points.csv.gz`: one row per scheduled point. `../frontier/<circuit>/<hardware>.json`: each "
              "frontier point in full, with its qubit profile; `scripts/draw_chip.py --result <file>` draws its chip."]
    if failed:
        readme += [f"\n**{len(failed)} job(s) failed** (see logs/):\n"] + [f"- {job}" for job in failed]
    (out / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")
    print(f"{len(jobs)} jobs, {len(fronts)} frontier points, {n_points} points collected, {len(failed)} failed jobs")
    print(f"written: {out}/")
    return 0


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    raise SystemExit(main(sys.argv))
