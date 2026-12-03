"""L1 (sims): the erasure experiment's factor table (v1.7, decision 72.3) and its format for the estimator."""

import math

import pytest
import yaml

from sims.experiments import erasure
from ion_estimator.erasure import load_erasure_table


def _rows(decoder="heralded"):
    rows = []
    for d, x, ez, ex in [(3, 0.0, 100, 100), (3, 1.0, 200, 200), (3, 0.3, 120, 130)]:
        for basis, e in (("Z", ez), ("X", ex)):
            rows.append(dict(decoder=decoder, d=d, x=x, basis=basis, errors=e, shots=1_000_000, rounds=9))
    return rows


@pytest.mark.decision(72)
def test_factor_is_one_at_zero_and_the_ratio_of_per_round_errors():
    f = erasure.factors(_rows(), "heralded")[3]
    assert [q[0] for q in f] == [0.0, 0.3, 1.0]
    assert f[0][3] == pytest.approx(1.0)
    assert f[2][3] == pytest.approx(f[2][1] / f[0][1])
    assert f[2][3] == pytest.approx(2.0, rel=1e-3)          # double the errors in both bases, small P
    assert all(q[4] > 0 for q in f)


@pytest.mark.decision(72)
def test_other_decoders_and_missing_baselines_are_left_out():
    rows = _rows() + _rows("pymatching")
    assert set(erasure.factors(rows, "pymatching")) == {3}
    no_zero = [r for r in _rows() if r["x"] != 0.0]
    assert erasure.factors(no_zero, "heralded") == {}


@pytest.mark.decision(72)
def test_table_written_in_the_form_the_estimator_reads(tmp_path):
    f = erasure.factors(_rows(), "heralded")
    table = {"distances": {d: {"x": [q[0] for q in pts], "factor": [q[3] for q in pts]} for d, pts in f.items()}}
    (tmp_path / "erasure_gen3.yaml").write_text(yaml.safe_dump(table))
    t = load_erasure_table(tmp_path, "gen3")
    assert t.factor(0.0, 3) == pytest.approx(1.0)
    assert t.factor(1.0, 3) == pytest.approx(f[3][2][3])
    assert math.isfinite(t.factor(0.5, 3))
