#!/usr/bin/env python3
"""Legacy (batches before v1.4, with results/*.json): collect a batch into summary.csv and summary.md.

    .venv/bin/python scripts/summarize_runs.py runs/results/<run folder>

summary.csv: one row per frontier point of every job.
summary.md:  one row per job: accepted points, the smallest and the fastest frontier point, or the
             rejection reasons if nothing was accepted.
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter
from pathlib import Path


def _fmt_t(t: float) -> str:
    return f"{t:.3g} s" if t >= 1 else (f"{t * 1e3:.3g} ms" if t >= 1e-3 else f"{t * 1e6:.3g} µs")


def _shares(s: dict) -> str:
    return " ".join(f"{k}:{v:.0%}" for k, v in s.items() if v >= 0.005)


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__)
        return 2
    run = Path(argv[1])
    results = sorted((run / "results").glob("*.json"))
    status = {}
    if (run / "status.txt").exists():
        for line in (run / "status.txt").read_text().splitlines():
            code, _, job = line.partition(" ")
            status[job] = int(code)

    rows, md = [], []
    md.append(f"# Batch summary: {run.name}\n")
    md.append("| circuit | hardware | model | accepted | smallest frontier point | fastest frontier point | notes |")
    md.append("|---|---|---|---|---|---|---|")
    for path in results:
        data = json.loads(path.read_text())
        pts = data["all_points"]
        front = data["frontier"]
        acc = sum(p["accepted"] for p in pts)
        for p in front:
            rows.append({
                "circuit": data["circuit"], "hardware": data["hardware"], "model": data["model"],
                "hardware_base": data.get("hardware_base", data["hardware"]),
                "G": data.get("layout_variant", {}).get("G", 1),
                "crystal_ions": data.get("layout_variant", {}).get("crystal_ions", "patch"),
                "route_model": data.get("layout_variant", {}).get("route_model", "flat"),
                "d": p["d"], "F_T": p["F_T"], "F_Y": p["F_Y"], "factory_tiles": p.get("factory_tiles", 0),
                "physical_qubits": p["physical_qubits"], "runtime_s": p["runtime"],
                "lower_bound_s": p["lower_bound"]["bound"], "P_fail": p["P_fail"],
                "P_mem": p["P_mem"], "P_T": p["P_T"], "P_Y": p["P_Y"], "P_syn": p["P_syn"],
                "zone_share": p["bottleneck_shares"].get("zone", 0),
                "factory_share": p["bottleneck_shares"].get("factory", 0),
                "reaction_share": p["bottleneck_shares"].get("reaction", 0),
                "n_sweeps": p["n_sweeps"], "n_T": p["n_T"],
                "transport_share": p.get("transport_share", 0.0), "n_cross_tile": p.get("n_cross_tile", 0),
                "tiles_used": p.get("layout", {}).get("G", 1), "data_tiles": p.get("layout", {}).get("data_tiles", 1),
            })
        if front:
            small = front[0]
            fast = front[-1]
            cell = lambda p: (f"d={p['d']} F_T={p['F_T']} F_Y={p['F_Y']}: {p['physical_qubits']} qubits, "
                              f"{_fmt_t(p['runtime'])} [{_shares(p['bottleneck_shares'])}]")
            notes = ""
            md.append(f"| {data['circuit']} | {data['hardware']} | {data['model']} | {acc}/{len(pts)} "
                      f"| {cell(small)} | {cell(fast)} | {notes} |")
        else:
            reasons = Counter(r.split(":", 1)[0] for p in pts for r in p["reasons"])
            notes = "; ".join(f"{n}× {r}" for r, n in reasons.most_common(3))
            md.append(f"| {data['circuit']} | {data['hardware']} | {data['model']} | 0/{len(pts)} | – | – | {notes} |")

    failed = [job for job, code in status.items() if code != 0]
    if failed:
        md.append(f"\n**{len(failed)} job(s) failed** (see logs/):\n")
        md += [f"- {job}" for job in sorted(failed)]

    if rows:
        with open(run / "summary.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    (run / "summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"{len(results)} results, {len(rows)} frontier points, {len(failed)} failed jobs")
    print(f"written: {run / 'summary.md'}" + (f", {run / 'summary.csv'}" if rows else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
