#!/usr/bin/env python3
"""Write the hardware generation files (design decisions 52-56, 59).

Generation 0 is today's measured machine (the values of old_configs/qccd_2025_measured.yaml). Each
later generation applies the rules:
    zone capacity S x 2;  gate errors p_1q and p_2q x 1/2;  every operation, transport, cooling and
    readout time x 1/sqrt(2) (halved every two generations);  coherence time T2 x 2^(1/3) (doubled every
    three generations);  crystal size c x 2 every two generations.
Held at generation 0: A, p_th, the decoder, N_max. (p_1q and T2 were held until decision 67.)

The files are ordinary hardware files (decision 54): edit any of them by hand afterwards, and say so
in the value's source. Running this script again overwrites them, so it refuses unless --force.

    .venv/bin/python scripts/make_generations.py [--force] [--generations 7]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "configs/hardware/old_configs/qccd_2025_measured.yaml"
OUT = ROOT / "configs/hardware"
TIMES = {"gates": ["t_1q", "t_2q", "t_reposition", "t_measure", "t_reset"],
         "transport": ["t_hop", "t_split", "t_merge", "t_junction_in", "t_junction_out", "t_cool"]}
C0 = 2


def num(x: float) -> str:
    return f"{x:.4g}"


def line(key: str, value, unit: str, prov: str, source: str, pad: int = 18) -> str:
    source = source.replace('"', "'")
    return f"  {key + ':':<{pad}} {{value: {value}, unit: \"{unit}\", provenance: {prov}, source: \"{source}\"}}"


def generation(base: dict, n: int) -> str:
    f = 2 ** (-n / 2)
    rule_t = f"generation 0 x (1/sqrt 2)^{n} = x {f:.3g}, rule 53"

    def held(sec: str, key: str) -> str:
        p = base[sec][key]
        src = p["source"] if n == 0 else f"held at generation 0 (rule 53): {p['source']}"
        return line(key, p["value"], p.get("unit", ""), p["provenance"], src)

    def timed(sec: str, key: str) -> str:
        p = base[sec][key]
        if n == 0:
            return line(key, p["value"], p["unit"], p["provenance"], p["source"])
        return line(key, num(p["value"] * f), p["unit"], "computed", f"{rule_t}; generation 0: {p['value']} {p['unit']}")

    def scaled(sec: str, key: str, factor: float, rule: str) -> str:
        p = base[sec][key]
        unit = p.get("unit", "")
        if n == 0:
            return line(key, p["value"], unit, p["provenance"], p["source"])
        was = f"{p['value']} {unit}".strip()
        return line(key, num(p["value"] * factor), unit, "computed", f"generation 0 x {rule}; generation 0: {was}")

    S0, p0 = base["machine"]["S"], base["gates"]["p_2q"]
    c = C0 * 2 ** (n // 2)
    out = [
        f"# Hardware generation {n} of the rule-based roadmap (design decisions 52-56, 59).",
        "#",
        "# Generation 0 is today's measured machine. Each generation: zone capacity x 2, gate errors (p_1q, p_2q)",
        "# x 1/2, every operation, transport, cooling and readout time x 1/sqrt(2), T2 x 2^(1/3) (doubled every",
        "# three generations; decision 67); crystal size x 2 every two generations. Held: A, p_th, the decoder,",
        "# N_max. No vendor projection is used.",
        "# Written by scripts/make_generations.py; an ordinary file from then on (decision 54): a value edited",
        "# by hand should say so in its source. The chip (tiles, placement, factories) is not set here: the",
        "# solver chooses it per circuit (decision 55). Coolant ions are not modelled (decision 62b).",
        "",
        f"name: gen{n}",
        f"description: Hardware generation {n}" + (" (today's measured machine)" if n == 0 else " (rules 53 and 56 applied to generation 0)"),
        f"generation: {n}",
        "",
        "machine:",
        held("machine", "N_max"),
        line("S", S0["value"] * 2 ** n, "ions", S0["provenance"] if n == 0 else "computed",
             S0["source"] if n == 0 else f"generation 0 x 2^{n}, rule 53; generation 0: {S0['value']} ions"),
        "",
        "layout:",
        line("crystal_ions", c, "ions", "chosen",
             "junction transport is shown for two-ion crystals (Burton et al. 2023), decision 56" if n == 0
             else f"generation 0 ({C0}) x 2 every two generations, rule 56"),
        "",
        "gates:",
        scaled("gates", "p_1q", 2.0 ** -n, f"(1/2)^{n}, rules 53 and 67"),
        line("p_2q", p0["value"] if n == 0 else num(p0["value"] / 2 ** n), "", p0["provenance"] if n == 0 else "computed",
             p0["source"] if n == 0 else f"generation 0 x (1/2)^{n}, rule 53; generation 0: {p0['value']}"),
    ]
    out += [timed("gates", k) for k in TIMES["gates"]]
    out += ["", "transport:"] + [timed("transport", k) for k in TIMES["transport"][:-1]]
    out += [held("transport", "junctions_per_trip"), timed("transport", "t_cool")]
    out += ["", "memory:", scaled("memory", "T2", 2 ** (n / 3), f"2^({n}/3) = x {2 ** (n / 3):.3g}, rule 67")]
    out += ["", "decoder:"] + [held("decoder", k) for k in ("alpha_dec", "beta_dec", "t_comm", "t_compute")]
    out += ["", "code:", held("code", "A"), held("code", "p_th"), ""]
    return "\n".join(out)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--force", action="store_true", help="overwrite existing generation files")
    ap.add_argument("--generations", type=int, default=7)
    a = ap.parse_args(argv)
    base = yaml.safe_load(BASE.read_text())
    for n in range(a.generations):
        path = OUT / f"gen{n}.yaml"
        if path.exists() and not a.force:
            print(f"{path.name} exists; not overwritten (use --force)")
            continue
        path.write_text(generation(base, n))
        print(f"wrote {path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
