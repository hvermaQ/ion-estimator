"""L4: a batch job's outputs on disk (decision 63)."""

import csv
import gzip
import json
import sys
import warnings
from dataclasses import replace
import pytest
import yaml
from conftest import ROOT
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import FactoryChoice, YStateSupply
from ion_estimator.hardware import HardwareModel
from ion_estimator.library import build
from ion_estimator.lowering import lower
from ion_estimator.report import POINT_COLUMNS, write_job
from ion_estimator.scheduler import QubitProfile
from ion_estimator.solver import DEFAULT_TILES, PointResult, estimate, pareto, tile_counts
from ion_estimator.tiled import schedule_tiled

GEN = {n: ROOT / f"configs/hardware/gen{n}.yaml" for n in range(7)}

def small_estimate(circ, gen, model):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return estimate(circ, load_hardware(GEN[gen]), model)


@pytest.mark.decision("52-63")
def test_batch_folder(tmp_path, roadmap):
    for gen in (1, 3):
        res = small_estimate(build("toffoli"), gen, roadmap)
        f = write_job(res, tmp_path, f"toffoli__gen{gen}__roadmap")
        assert f == tmp_path / "frontier" / "toffoli" / f"gen{gen}.json"
    data = json.loads((tmp_path / "frontier/toffoli/gen3.json").read_text())
    assert data["generation"] == 3 and data["points"]["scheduled"] > 0 and data["points"]["skipped"] > 0
    p = data["frontier"][0]
    assert p["qubit_profile"]["columns"] == ["start_s", "data", "factory", "y_units", "stock"] and p["qubit_profile"]["segments"]
    assert "all_points" not in data and "schedule" not in p

    sys.path.insert(0, str(ROOT / "scripts"))
    import summarize_runs
    assert summarize_runs.main(["summarize_runs.py", str(tmp_path)]) == 0
    assert not (tmp_path / "points").exists()
    with gzip.open(tmp_path / "points.csv.gz", "rt") as fh:
        rows = list(csv.DictReader(fh))
    assert rows and tuple(rows[0]) == POINT_COLUMNS
    assert len(rows) == data["points"]["scheduled"]          # generation 1 schedules nothing
    assert sum(int(r["on_frontier"]) for r in rows) == len(data["frontier"])
    table = (tmp_path / "summary/generations.md").read_text()
    assert "| toffoli | gen 3 | – |" in table
    assert {x.name for x in (tmp_path / "summary").iterdir()} == {"README.md", "frontier_points.csv", "jobs.csv",
                                                                   "generations.csv", "generations.md"}
