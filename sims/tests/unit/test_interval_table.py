"""L1 (sims): write_interval_table.py, the table the tuned scheduler reads."""

from pathlib import Path
import pytest
import yaml
from sims import write_interval_table as w

ROOT = Path(__file__).resolve().parents[2]

FIT = ROOT / "configs/fits/interval_gen3_20261120_131637.yaml"

COUNTS = ROOT / "sims/results/interval_gen3_p0.002_pymatching.csv"

needs_data = pytest.mark.skipif(not (FIT.exists() and COUNTS.exists()), reason="gen3 experiment-11 files absent")


@needs_data
def test_table_keeps_every_simulated_wait_and_the_fit_optimum():
    t = w.build("gen3", [FIT])
    e = t["distances"][5]
    assert e["tau_star"] == pytest.approx(0.0364, rel=0.02)            # the fit's tau* (feasible)
    assert e["ratio"][0] == 1.0 and e["waits"][0] == 0.0
    assert e["waits"][-1] == pytest.approx(0.651751)                   # past the fit's 30x cut (71i)
    assert e["ratio"][-1] == pytest.approx(316, rel=0.03)
    i = e["waits"].index(next(x for x in e["waits"] if abs(x - 0.0846854) < 1e-6))
    assert e["ratio"][i] == pytest.approx(8.23, rel=0.01)               # the same point as in the fit file
    assert set(t["distances"]) == {3, 5, 7, 9}


@needs_data
def test_first_source_wins_and_the_overlap_is_reported():
    t = w.build("gen3", [FIT, FIT])
    o = t["distances"][3]["overlap"][0]
    assert o["source"] == FIT.name and o["max_ratio_rel_diff"] == 0.0 and o["common_waits"] > 5


@needs_data
def test_never_writes_over_an_existing_table(tmp_path):
    out = tmp_path / "interval_gen3.yaml"
    assert w.main(["--noise", "gen3", str(FIT), "--out", str(out)]) == 0
    assert yaml.safe_load(out.read_text())["distances"][7]["tau_star"] > 0
    assert w.main(["--noise", "gen3", str(FIT), "--out", str(out)]) == 1


def test_wrong_generation_refused(tmp_path):
    p = tmp_path / "interval_gen4_x.yaml"
    p.write_text("noise: gen4\nT2: 1.0\ndistances: {}\n")
    with pytest.raises(ValueError):
        w.build("gen3", [p])
