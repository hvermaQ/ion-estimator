"""The simulation tests need the simulation environment (`.venv-sims`: stim, sinter, pymatching, ldpc).
Under the estimator's own environment they are skipped at collection.

Levels as for the estimator (v1.8, docs/testing.md): unit/, component/, invariants/ run by default; e2e/
(sampling) and external/ (published circuits, Selene) with `-m e2e`, `-m external`."""

import sys
import warnings
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))          # for `import sims`
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))  # the estimator

try:
    import stim  # noqa: F401
except ImportError:
    collect_ignore_glob = ["*/test_*.py", "test_*.py"]

LEVELS = ("unit", "component", "invariants", "e2e", "external")


def pytest_collection_modifyitems(config, items):
    for item in items:
        parts = Path(str(item.fspath)).parts
        for level in LEVELS:
            if level in parts:
                item.add_marker(getattr(pytest.mark, level))


@pytest.fixture(autouse=True)
def _quiet():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield
