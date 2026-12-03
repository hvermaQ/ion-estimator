#!/usr/bin/env python3
"""Compare two batches job by job: typically one run on the assumed values and one linked to the fits.

    .venv/bin/python scripts/compare_runs.py runs/results/<assumed run> runs/results/<fitted run>

For every circuit x hardware present in both: whether a frontier exists, and for the smallest and the
fastest frontier point the distance, qubits, runtime and P_mem of each run and the ratio second / first.
Also a tuned batch against its every_sweep twin (decision 71k): the same machine (circuit, hardware, d,
tiles, placement, factories, design, P_syn) accepted in both runs, its runtime and P_mem ratios.
Writes compare_<second run>.md and .csv into the first run's summary/ folder and prints the table.
"""

from __future__ import annotations

import csv
import gzip
import json
import statistics
import sys
from pathlib import Path

POINT_KEY = ("circuit", "hardware", "d", "tiles", "placement", "n_F", "F_T", "F_Y", "factory_design", "P_syn")


def load(run: Path) -> dict:
    """{(circuit, hardware): {"error_values", "round_interval", "accepted", "small": point, "fast": point}}."""
    out = {}
    for path in sorted((run / "frontier").glob("*/*.json")):
        d = json.loads(path.read_text())
        front = d["frontier"]
        # the folder name tells two files of one circuit apart (e.g. bell_t.qasm and bell_t.ll)
        out[path.parent.name, d.get("hardware_base") or d["hardware"]] = {
            "error_values": d.get("error_values", "assumed"), "generation": d.get("generation"),
            "round_interval": d.get("round_interval", "every_sweep"),
            "accepted": d["points"]["accepted"], "small": front[0] if front else None, "fast": front[-1] if front else None}
    return out


def load_points(run: Path) -> dict:
    """{point key: (runtime_s, P_mem)} of the points accepted in a batch (points.csv.gz, or points/*.csv
    before it is collected)."""
    rows: list[dict] = []
    gz = run / "points.csv.gz"
    if gz.exists():
        with gzip.open(gz, "rt", newline="") as fh:
            rows = list(csv.DictReader(fh))
    else:
        for path in sorted((run / "points").glob("*.csv")):
            with open(path, newline="") as fh:
                rows += list(csv.DictReader(fh))
    return {tuple(r.get(k, "") for k in POINT_KEY): (float(r["runtime_s"]), float(r["P_mem"]))
            for r in rows if r.get("accepted") == "1"}


def matched(pa: dict, pb: dict) -> dict:
    """Runtime and P_mem ratios (second / first) over the machines accepted in both runs."""
    keys = sorted(set(pa) & set(pb))
    rt = [pb[k][0] / pa[k][0] for k in keys if pa[k][0] > 0]
    pm = [pb[k][1] / pa[k][1] for k in keys if pa[k][1] > 0]
    return {"n": len(keys), "runtime": rt, "P_mem": pm}


def compare(a: dict, b: dict) -> list[dict]:
    rows = []
    for key in sorted(set(a) & set(b), key=lambda k: (k[0], a[k]["generation"] if a[k]["generation"] is not None else -1, k[1])):
        x, y = a[key], b[key]
        row = {"circuit": key[0], "hardware": key[1], "accepted_1": x["accepted"], "accepted_2": y["accepted"]}
        for which in ("small", "fast"):
            p, q = x[which], y[which]
            for tag, pt in (("1", p), ("2", q)):
                row[f"{which}_d_{tag}"] = pt["d"] if pt else ""
                row[f"{which}_qubits_{tag}"] = pt["physical_qubits"] if pt else ""
                row[f"{which}_runtime_s_{tag}"] = pt["runtime"] if pt else ""
                row[f"{which}_P_mem_{tag}"] = pt.get("P_mem", "") if pt else ""
            row[f"{which}_qubits_ratio"] = q["physical_qubits"] / p["physical_qubits"] if p and q else ""
            row[f"{which}_runtime_ratio"] = q["runtime"] / p["runtime"] if p and q else ""
            row[f"{which}_P_mem_ratio"] = (q["P_mem"] / p["P_mem"]
                                           if p and q and p.get("P_mem") and q.get("P_mem") is not None else "")
        rows.append(row)
    return rows


def _t(t) -> str:
    if t == "":
        return "–"
    return f"{t * 1e3:.3g} ms" if t < 1 else (f"{t:.3g} s" if t < 600 else f"{t / 3600:.3g} h")


def report(rows: list[dict], name1: str, name2: str, ev1: str, ev2: str, ri1: str = "every_sweep",
           ri2: str = "every_sweep", same: dict | None = None) -> str:
    lines = [f"# {name2} against {name1}", "",
             f"- Run 1: `{name1}`, error values: {ev1}, round interval: {ri1}",
             f"- Run 2: `{name2}`, error values: {ev2}, round interval: {ri2}",
             "- Ratios are run 2 / run 1. 'Smallest' is the frontier point with the fewest qubits, 'fastest' the one with",
             "  the shortest runtime. A dash: no accepted point.", ""]
    both = [r for r in rows if r["small_qubits_ratio"] != ""]
    only1 = sum(1 for r in rows if r["small_qubits_1"] != "" and r["small_qubits_2"] == "")
    only2 = sum(1 for r in rows if r["small_qubits_1"] == "" and r["small_qubits_2"] != "")
    lines.append(f"Jobs in both runs: {len(rows)}; with a frontier in both: {len(both)}; only in run 1: {only1}; only in run 2: {only2}.")
    if both:
        for label, key in (("qubits of the smallest point", "small_qubits_ratio"), ("runtime of the smallest point", "small_runtime_ratio"),
                           ("P_mem of the smallest point", "small_P_mem_ratio"),
                           ("qubits of the fastest point", "fast_qubits_ratio"), ("runtime of the fastest point", "fast_runtime_ratio"),
                           ("P_mem of the fastest point", "fast_P_mem_ratio")):
            v = [r[key] for r in both if r[key] != ""]
            if v:
                lines.append(f"- {label}: median ratio {statistics.median(v):.3g} (range {min(v):.3g} to {max(v):.3g})")
    if same and same["n"]:
        lines.append(f"- the same machine accepted in both runs ({same['n']} points):")
        for label in ("runtime", "P_mem"):
            v = same[label]
            if v:
                lines.append(f"    {label}: median ratio {statistics.median(v):.3g} (range {min(v):.3g} to {max(v):.3g})")
    lines += ["", "| circuit | hardware | smallest: d, qubits, runtime (1) | (2) | qubits × | runtime × | fastest: runtime (1) | (2) | × |",
              "|---|---|---|---|---|---|---|---|---|"]

    def pt(r, which, tag):
        if r[f"{which}_qubits_{tag}"] == "":
            return "–"
        return f"d = {r[f'{which}_d_{tag}']}, {r[f'{which}_qubits_{tag}']} q, {_t(r[f'{which}_runtime_s_{tag}'])}"

    def ratio(v):
        return f"{v:.3g}" if v != "" else "–"
    for r in rows:
        lines.append(f"| {r['circuit']} | {r['hardware']} | {pt(r, 'small', '1')} | {pt(r, 'small', '2')} | "
                     f"{ratio(r['small_qubits_ratio'])} | {ratio(r['small_runtime_ratio'])} | "
                     f"{_t(r['fast_runtime_s_1'])} | {_t(r['fast_runtime_s_2'])} | {ratio(r['fast_runtime_ratio'])} |")
    return "\n".join(lines) + "\n"


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        print(__doc__)
        return 2
    r1, r2 = Path(argv[1]), Path(argv[2])
    a, b = load(r1), load(r2)
    rows = compare(a, b)
    if not rows:
        print("no job is in both runs")
        return 1
    ev = lambda d: ", ".join(sorted({v["error_values"] for v in d.values()}))   # noqa: E731
    ri = lambda d: ", ".join(sorted({v["round_interval"] for v in d.values()}))   # noqa: E731
    text = report(rows, r1.name, r2.name, ev(a), ev(b), ri(a), ri(b), matched(load_points(r1), load_points(r2)))
    out = r1 / "summary"
    out.mkdir(exist_ok=True)
    stem, n = f"compare_{r2.name}", 2
    while (out / f"{stem}.md").exists() or (out / f"{stem}.csv").exists():   # never overwrite an earlier comparison
        stem, n = f"compare_{r2.name}_{n}", n + 1
    (out / f"{stem}.md").write_text(text)
    with open(out / f"{stem}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(text)
    print(f"Written: {out / f'{stem}.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
