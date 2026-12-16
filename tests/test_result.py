"""checks on the workflow's final model (skipped until the workflow has been run)."""
from pathlib import Path

import cobra
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
FINAL = ROOT / "results/biomass/final_model_fba.xml"


@pytest.fixture(scope="module")
def model():
    if not FINAL.exists():
        pytest.skip("run the workflow first")
    m = cobra.io.read_sbml_model(str(FINAL))
    medium = pd.read_csv(ROOT / "data/processed/medium.csv")
    for ex in m.exchanges:
        ex.lower_bound = 0.0
    for row in medium.itertuples():
        m.reactions.get_by_id(row.exchange_id).lower_bound = row.lower_bound
    m.objective = "r_2111"
    return m


def test_grows_with_maintenance_and_no_free_supplies(model):
    assert all(r.bounds == (0.0, 0.0) for r in model.reactions if r.id.startswith(("Sk_", "DM_")))
    assert model.reactions.r_4046.lower_bound > 0          # maintenance on
    assert model.slim_optimize() > 0.01


def test_no_growth_without_glucose(model):
    with model:
        model.reactions.r_1714.lower_bound = 0.0
        for ex in ["r_1548", "r_1671", "r_1947", "r_2028", "r_2067"]:   # vitamins
            model.reactions.get_by_id(ex).lower_bound = 0.0
        value = model.slim_optimize()
    assert value != value or value < 1e-6                 # infeasible or zero


def test_labelled_as_phaffia(model):
    assert model.annotation.get("taxonomy") == "264483"
