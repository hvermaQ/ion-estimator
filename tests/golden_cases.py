"""The end-to-end reference cases (v1.8, L4): which estimates are stored in tests/golden/, and what is kept.

Small set (2026-11-23): Toffoli, GHZ-8, QFT-4 and Cuccaro n = 3 at generations 0, 3 and 6, with the
roadmap model and the assumed values. Kept per estimate: the point counts and every frontier point's machine and
figures. Compared exactly for counts and choices, floats to 1e-9 relative. The files change only through
scripts/update_golden.py --write, which prints the differences first."""

from __future__ import annotations

import json
import math
import sys
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ion_estimator.config import hardware_path, load_hardware, load_model  # noqa: E402
from ion_estimator.library import build  # noqa: E402
from ion_estimator.report import point_counts  # noqa: E402
from ion_estimator.solver import estimate  # noqa: E402

GOLDEN = Path(__file__).resolve().parent / "golden"
CIRCUITS = [("toffoli", {}), ("ghz", {"n": 8}), ("qft", {"n": 4}), ("cuccaro_adder", {"n": 3})]
GENS = (0, 3, 6)
MODEL = "roadmap"
REL = 1e-9
POINT_FIELDS = ("d", "F_T", "F_Y", "placement", "factory_tiles", "factory_design", "P_syn", "physical_qubits",
                "avg_qubits", "chip_places", "runtime", "P_fail", "P_mem", "P_T", "P_Y", "n_sweeps")


def case_name(circ: str, kw: dict, gen: int) -> str:
    args = "_".join(f"{k}={v}" for k, v in sorted(kw.items()))
    return f"{circ}{'_' + args if args else ''}__gen{gen}__{MODEL}"


def cases():
    return [(c, kw, g) for c, kw in CIRCUITS for g in GENS]


def compute(circ: str, kw: dict, gen: int) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = load_model(ROOT / f"configs/model/{MODEL}.yaml")
        res = estimate(build(circ, **kw), load_hardware(hardware_path(f"gen{gen}")), model)
    front = []
    for p in res.frontier:
        row = {f: getattr(p, f) for f in POINT_FIELDS}
        row["tiles"] = p.layout.get("G", 1)
        front.append(row)
    return {"case": case_name(circ, kw, gen), "error_values": res.error_values, "round_interval": res.round_interval,
            "points": point_counts(res), "frontier": front}


def path(name: str) -> Path:
    return GOLDEN / f"{name}.json"


def load(name: str) -> dict | None:
    p = path(name)
    return json.loads(p.read_text()) if p.exists() else None


def differences(old, new, where: str = "") -> list[str]:
    """Readable differences: counts and strings exactly, floats to REL."""
    out = []
    if isinstance(old, dict) and isinstance(new, dict):
        for k in sorted(set(old) | set(new), key=str):
            if k not in old:
                out.append(f"{where}.{k}: new {new[k]!r}")
            elif k not in new:
                out.append(f"{where}.{k}: gone (was {old[k]!r})")
            else:
                out += differences(old[k], new[k], f"{where}.{k}")
    elif isinstance(old, list) and isinstance(new, list):
        if len(old) != len(new):
            out.append(f"{where}: {len(old)} entries, now {len(new)}")
        for i, (a, b) in enumerate(zip(old, new)):
            out += differences(a, b, f"{where}[{i}]")
    elif isinstance(old, float) or isinstance(new, float):
        if not (isinstance(old, (int, float)) and isinstance(new, (int, float))
                and math.isclose(old, new, rel_tol=REL, abs_tol=1e-300)):
            out.append(f"{where}: {old!r} -> {new!r}")
    elif old != new:
        out.append(f"{where}: {old!r} -> {new!r}")
    return out
