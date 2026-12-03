"""Shared fixtures and the level markers (v1.8, docs/testing.md).

Tests sit in levels: unit/ (L1), component/ (L2), invariants/ (L3), e2e/ (L4), external/ (L5). Each test
gets its folder's marker automatically; plain `pytest` runs L1-L3 (pytest.ini), `-m e2e`, `-m external` and
`-m slow` the rest. `@pytest.mark.decision(n)` tags a test with the design decision(s) it checks
(scripts/test_map.py lists them)."""

import sys
import warnings
from dataclasses import replace
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))          # tests/helpers.py
sys.path.insert(0, str(ROOT / "scripts"))                         # compare_runs, the exporters

from ion_estimator.config import load_hardware, load_model  # noqa: E402
from ion_estimator.hardware import HardwareModel  # noqa: E402

HW_PATH = ROOT / "configs/hardware/example_placeholder.yaml"
MODEL_PATH = ROOT / "configs/model/default.yaml"
LEVELS = ("unit", "component", "invariants", "e2e", "external")


def pytest_collection_modifyitems(config, items):
    for item in items:
        parts = Path(str(item.fspath)).parts
        for level in LEVELS:
            if level in parts:
                item.add_marker(getattr(pytest.mark, level))


@pytest.fixture
def hw() -> HardwareModel:
    return HardwareModel.from_config(load_hardware(HW_PATH))


@pytest.fixture
def model():
    return load_model(MODEL_PATH)


@pytest.fixture
def random_model():
    return load_model(ROOT / "configs/model/random.yaml")


@pytest.fixture
def tiled():
    return load_model(ROOT / "configs/model/tiled.yaml")


@pytest.fixture(scope="module")
def roadmap():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = load_model(ROOT / "configs/model/roadmap.yaml")
    # a small scan, enough to exercise every scan variable
    return replace(m, scan_d=(3, 5), scan_F_T=(1, 2, 4), scan_F_Y=(1,), scan_tiles=(1, 4), scan_factory_tiles=(1, 2))


def with_hw(hw, **kw):
    return replace(hw, **kw)
