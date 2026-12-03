"""L5 (sims, opt-in): the Selene cross-check (needs .venv-selene)."""

import pytest

pytest.importorskip("guppylang")
pytest.importorskip("selene_sim")

from dataclasses import replace
from sims.experiments.interval import scaled_noise  # noqa: E402
from sims.memory import memory_circuit  # noqa: E402
from sims.selene_check import op_table, run_selene  # noqa: E402
from sims.surface import Patch  # noqa: E402


@pytest.mark.parametrize("basis", ["X", "Z"])
def test_noiseless_circuit_fires_no_detector_on_selene(basis):
    nz, _ = scaled_noise(3, 2e-3, 0.0, 0.0)
    quiet = replace(nz, p_1q=0, p_2q=0, p_meas=0, p_reset=0, idle_rate=0)
    c = memory_circuit(3, 2, basis, quiet)
    m = run_selene(c, Patch(3).data_qubits, 30, seed=1)
    det, obs = c.compile_m2d_converter().convert(measurements=m, separate_observables=True)
    assert det.sum() == 0 and obs.sum() == 0


def test_every_cx_joins_a_data_qubit_and_a_helper():
    nz, _ = scaled_noise(3, 2e-3, 0.0, 0.0)
    rows, probs, n_d, n_h, n_m = op_table(memory_circuit(3, 3, "X", nz), Patch(3).data_qubits)
    assert (n_d, n_h) == (9, 8) and n_m == 3 * 8 + 9
    assert all(r[1] != r[3] for r in rows if r[0] == 3)
