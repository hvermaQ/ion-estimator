#!/usr/bin/env python3
"""One table of every fit in configs/fits: per noise and decoder, the values the estimator can use.

    .venv-sims/bin/python -m sims.summarize_fits            (from ion-estimator/)
Writes configs/fits/summary.md and summary.csv, and prints the table.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import yaml

FITS = Path(__file__).resolve().parents[1] / "configs/fits"
# one family, several names ("none": fully post-selected circuits, reported on the matching row)
MATCHING = {"pymatching": "matching", "ordered": "matching", "none": "matching"}
COLUMNS = ("noise", "decoder", "A", "A_err", "p_th", "p_th_err", "alpha_th", "alpha_th_err", "c_idle", "c_idle_err",
           "two_rounds_over_one", "t_memory_d5_us", "beta_memory", "t_joint_d5_us", "beta_joint", "k_needed",
           "line_pairs_over_together", "c_inj_corner", "c_inj_li", "c_inj_hook", "y_rounds_d5", "cultivation_attempts",
           "cultivation_error")


def _val(entry, key):
    v = (entry or {}).get(key) or {}
    return v.get("value"), v.get("err")


def collect(fits_dir: Path = FITS) -> list[dict]:
    rows: dict = {}

    def row(noise, decoder):
        return rows.setdefault((noise, MATCHING.get(decoder, decoder)), {"noise": noise, "decoder": MATCHING.get(decoder, decoder)})

    for path in sorted(fits_dir.glob("*.yaml")):
        kind, _, noise = path.stem.partition("_")
        if kind == "distill":
            continue                                        # one file for every noise; reported separately
        data = yaml.safe_load(path.read_text()) or {}
        for dec, e in (data.get("decoders") or {}).items():
            r = row(noise, dec)
            if kind == "memory":
                (r["A"], r["A_err"]), (r["p_th"], r["p_th_err"]) = _val(e, "A"), _val(e, "p_th")
            elif kind == "cnot":
                r["alpha_th"], r["alpha_th_err"] = _val(e, "alpha_th")
                ratios = [q["ratio"] for q in e.get("error_per_cnot_step") or []]
                if ratios:
                    r["two_rounds_over_one"] = sum(ratios) / len(ratios)
            elif kind == "idle":
                r["c_idle"], r["c_idle_err"] = _val(e, "c_idle")
            elif kind == "tgadget":
                r["k_needed"] = e.get("k_needed")
            elif kind == "chain":
                ratios = [q["pairs_over_together"] for q in e.get("line") or [] if "pairs_over_together" in q]
                if ratios:
                    r["line_pairs_over_together"] = max(ratios)
            elif kind == "injection":
                for proto in ("corner", "li", "hook"):
                    if proto in e:
                        r[f"c_inj_{proto}"] = e[proto]["c_inj"]["value"]
            elif kind == "ystate":
                best = e.get("rounds_equivalent_best") or {}
                r["y_rounds_d5"] = best.get(5, best.get("5"))
            elif kind == "cultivation":
                at = (e.get("unitary") or {}).get("at_generation") or {}
                r["cultivation_attempts"], r["cultivation_error"] = at.get("attempts"), at.get("error_extrapolated")
            elif kind == "timing":
                for part in ("memory", "joint"):
                    at5 = [q["seconds_per_round"] for q in e.get(part) or [] if q["d"] == 5]
                    if at5:
                        r[f"t_{part}_d5_us"] = at5[0] * 1e6
                    if e.get(f"{part}_fit"):
                        r[f"beta_{part}"] = e[f"{part}_fit"]["beta"]
    order = {"matching": 0, "none": 0, "bposd": 1, "bplsd": 2, "belieffind": 3}
    return sorted(rows.values(), key=lambda r: (r["noise"] != "uniform", r["noise"], order.get(r["decoder"], 9)))


def _fmt(v, err=None) -> str:
    if v is None or v == "":
        return ""
    return f"{v:.4g}" + (f" ± {err:.2g}" if err is not None else "")


def main(argv: list[str] | None = None) -> int:
    fits_dir = Path(argv[0]) if argv else FITS
    rows = collect(fits_dir)
    if not rows:
        print(f"no fits in {fits_dir}")
        return 0
    with open(fits_dir / "summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        w.writerows([{k: r.get(k, "") for k in COLUMNS} for r in rows])
    head = ["noise", "decoder", "A", "p_th", "α_th", "idle weight c", "CNOT step: 2 rounds / 1", "decode, d = 5 (µs/round)", "β"]
    lines = ["# Fits from the simulations", "",
             "Written by `sims/summarize_fits.py`. Assumed today: `A` = 0.03, `p_th` = 0.01, `α_th` = 1/6, idle weight 1.",
             "Decode times are software on one core of this machine; `matching` is `pymatching` for one patch and",
             "`ordered` for patches joined by CNOTs. Empty cells: not fitted yet.", "",
             "| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for r in rows:
        t = " / ".join(x for x in (_fmt(r.get("t_memory_d5_us")), _fmt(r.get("t_joint_d5_us"))) if x)
        b = " / ".join(x for x in (_fmt(r.get("beta_memory")), _fmt(r.get("beta_joint"))) if x)
        lines.append("| " + " | ".join([r["noise"], r["decoder"], _fmt(r.get("A"), r.get("A_err")), _fmt(r.get("p_th"), r.get("p_th_err")),
                                         _fmt(r.get("alpha_th"), r.get("alpha_th_err")), _fmt(r.get("c_idle"), r.get("c_idle_err")),
                                         _fmt(r.get("two_rounds_over_one")), t, b]) + " |")
    head2 = ["noise", "decoder", "window k", "line: pairs / together", "c_inj corner", "c_inj Li", "c_inj hook",
             "Y operation, d = 5 (rounds)", "cultivation attempts", "cultivation error (stage 1)"]
    extra = [r for r in rows if any(r.get(k) is not None for k in COLUMNS[15:])]
    if extra:
        lines += ["", "Assumed today: window k = 3, two patches decoded together, c_inj = 1, a Y operation worth",
                  "floor(d/2) + 2 rounds of memory (4 at d = 5).", "", "| " + " | ".join(head2) + " |", "|" + "---|" * len(head2)]
        for r in extra:
            lines.append("| " + " | ".join([r["noise"], r["decoder"]] + [_fmt(r.get(k)) for k in COLUMNS[15:]]) + " |")
    d = fits_dir / "distill_15to1.yaml"
    if d.exists():
        dd = yaml.safe_load(d.read_text()) or {}
        lines += ["", f"15-to-1 fault counting (any noise): `c_out` = {_fmt(dd['c_out']['value'])} (bound 16), "
                      f"`c_rej` = {_fmt(dd['c_rej']['value'])} (bound 0)."]
    (fits_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[6:]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
