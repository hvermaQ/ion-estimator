"""L1: the batch comparison script (compare_runs.py)."""

import json
import sys
import warnings
from dataclasses import replace
import pytest
from conftest import ROOT
from ion_estimator.circuit import Circuit
from ion_estimator.config import load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import (FactoryChoice, YStateSupply, build_design, injection_error,
                                                prune_designs)
from ion_estimator.hardware import HardwareModel
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.qec import ions_per_patch, p_logical
from ion_estimator.scheduler import schedule
from ion_estimator.solver import estimate
from ion_estimator.tiled import schedule_tiled
import compare_runs  # noqa: E402

APOLLO = ROOT / "configs/hardware/old_configs/qccd_2029_apollo_roadmap.yaml"

def _batch(folder, error_values, scale):
    for circ, front in (("toffoli", [(3, 100, 2.0), (3, 300, 1.0)]), ("ccz", [])):
        d = folder / "frontier" / circ
        d.mkdir(parents=True)
        (d / "gen3.json").write_text(json.dumps({
            "circuit": circ, "hardware": "gen3", "hardware_base": "gen3", "generation": 3, "error_values": error_values,
            "points": {"accepted": len(front)},
            "frontier": [{"d": dd, "physical_qubits": q * scale, "runtime": t * scale} for dd, q, t in front]}))


def test_compare_two_batches(tmp_path, capsys):
    a, b = tmp_path / "x_assumed", tmp_path / "x_fitted"
    _batch(a, "assumed", 1)
    _batch(b, "fitted (pymatching): A, p_th", 2)
    assert compare_runs.main(["compare_runs.py", str(a), str(b)]) == 0
    rows = compare_runs.compare(compare_runs.load(a), compare_runs.load(b))
    t = next(r for r in rows if r["circuit"] == "toffoli")
    assert (t["small_qubits_ratio"], t["fast_runtime_ratio"]) == (2, 2) and t["small_qubits_1"] == 100
    assert next(r for r in rows if r["circuit"] == "ccz")["small_qubits_ratio"] == ""        # no frontier: a dash
    text = (a / "summary" / "compare_x_fitted.md").read_text()
    assert "error values: assumed" in text and "fitted (pymatching): A, p_th" in text
    assert "with a frontier in both: 1" in text and (a / "summary" / "compare_x_fitted.csv").exists()
