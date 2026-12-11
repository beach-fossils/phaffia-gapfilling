"""Config and medium handling. Fast: no model loading."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from samantha_gf.config import load_config  # noqa: E402
from samantha_gf.modelio import read_medium  # noqa: E402


@pytest.fixture(scope="module")
def cfg():
    return load_config()


def test_config_paths_exist(cfg):
    for key in ("inputs.draft_model", "inputs.template_model", "medium"):
        assert cfg.path(key).exists(), f"{key} -> {cfg.path(key)} missing"


def test_config_shortcuts(cfg):
    assert cfg.objective == "r_2111"
    assert cfg.ngam == "r_4046"
    assert cfg.solver == "gurobi"


def test_missing_key_raises(cfg):
    with pytest.raises(KeyError):
        cfg.get("inputs.does_not_exist")


def test_medium_is_glucose_only(cfg):
    """The agreed medium: glucose is the sole carbon source."""
    medium = read_medium(cfg.path("medium"))
    assert medium["r_1714"] < 0, "glucose exchange must allow uptake"
    # Other known carbon-source exchanges must not be open.
    for carbon_exchange in ("r_1715", "r_2058", "r_1710", "r_1687"):
        assert carbon_exchange not in medium
    assert all(v <= 0 for v in medium.values()), "lower bounds must be <= 0"


def test_medium_has_essential_minerals(cfg):
    medium = read_medium(cfg.path("medium"))
    for required in ("r_1654", "r_1992", "r_2005", "r_2060", "r_2100"):  # NH4, O2, Pi, SO4, H2O
        assert required in medium
