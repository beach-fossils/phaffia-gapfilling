"""The curated astaxanthin module must stay chemically correct.

These tests guard the one part of the project that is asserted rather than
derived: if someone edits the module tables, a mass-balance or connectivity
error has to fail here rather than quietly inflate the production ceiling.
"""
from __future__ import annotations

import sys
from pathlib import Path

import cobra
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from samantha_gf.config import load_config  # noqa: E402
from samantha_gf.universal import add_module, load_module  # noqa: E402

CONFIG_DIR = ROOT / "config"


@pytest.fixture(scope="module")
def module():
    return load_module(
        CONFIG_DIR / "astaxanthin_metabolites.tsv",
        CONFIG_DIR / "astaxanthin_module.tsv",
        name="astaxanthin",
    )


@pytest.fixture
def toy_model():
    """Minimal model: beta-carotene plus cofactors, all freely supplied.

    Function-scoped: each test mutates it by adding the module.

    Running the balance checks on a toy keeps the test fast and independent of
    the 7 MB SBML files.
    """
    model = cobra.Model("toy")
    specs = {
        "m_0117": ("beta-carotene", "C40H56", 0),
        "s_1212": ("NADPH", "C21H26N7O17P3", -4),
        "s_1207": ("NADP(+)", "C21H25N7O17P3", -3),
        "s_0794": ("H+", "H", 1),
        "s_1275": ("oxygen", "O2", 0),
        "s_0803": ("H2O", "H2O", 0),
    }
    mets = [
        cobra.Metabolite(mid, name=name, formula=formula, charge=charge, compartment="c")
        for mid, (name, formula, charge) in specs.items()
    ]
    model.add_metabolites(mets)
    # Built by hand rather than with model.add_boundary(): every metabolite here
    # is cytosolic, so cobra cannot infer an external compartment.
    for met in mets:
        supply = cobra.Reaction(f"SUPPLY_{met.id}", lower_bound=-1000.0, upper_bound=1000.0)
        model.add_reactions([supply])
        supply.add_metabolites({met: -1.0})
    return model


def test_module_tables_parse(module):
    assert len(module.metabolites) == 4
    assert len(module.reactions) == 5
    assert {r["reaction_id"] for r in module.reactions} >= {
        "ax_0001", "ax_0002", "ax_0003", "ax_0004"
    }


def test_all_reactions_mass_and_charge_balanced(toy_model, module):
    """add_module raises on imbalance; this asserts it does not raise."""
    add_module(toy_model, module)
    for rid in ("ax_0001", "ax_0002", "ax_0003", "ax_0004"):
        rxn = toy_model.reactions.get_by_id(rid)
        assert rxn.check_mass_balance() == {}, f"{rid} unbalanced: {rxn.check_mass_balance()}"


def test_pathway_is_a_connected_chain(toy_model, module):
    """beta-carotene -> echinenone -> 3-OH-echinenone -> phoenicoxanthin -> astaxanthin."""
    add_module(toy_model, module)
    chain = [
        ("ax_0001", "m_0117", "ax_echi"),
        ("ax_0002", "ax_echi", "ax_3hecho"),
        ("ax_0003", "ax_3hecho", "ax_phoen"),
        ("ax_0004", "ax_phoen", "ax_astax"),
    ]
    for rid, substrate, product in chain:
        rxn = toy_model.reactions.get_by_id(rid)
        assert substrate in {m.id for m in rxn.reactants}, f"{rid} missing substrate {substrate}"
        assert product in {m.id for m in rxn.products}, f"{rid} missing product {product}"


def test_oxygenase_steps_are_irreversible(toy_model, module):
    add_module(toy_model, module)
    for rid in ("ax_0001", "ax_0002", "ax_0003", "ax_0004"):
        assert toy_model.reactions.get_by_id(rid).lower_bound == 0


def test_astaxanthin_carries_flux_in_toy(toy_model, module):
    """With substrate and cofactors free, the chain must reach astaxanthin."""
    add_module(toy_model, module)
    toy_model.objective = "ax_DM_astax"
    flux = toy_model.slim_optimize()
    assert flux is not None and flux > 1e-6, f"astaxanthin unreachable in toy model (flux={flux})"


def test_module_is_rejected_if_unbalanced(toy_model, module):
    """A curation error must fail loudly, not silently create mass."""
    broken = module.reactions[0].copy()
    broken["reaction_id"] = "ax_broken"
    broken["equation"] = "m_0117 --> ax_echi"  # drops O2/NADPH: not balanced
    module_broken = type(module)(metabolites=module.metabolites, reactions=[broken], name="broken")
    with pytest.raises(ValueError, match="unbalanced"):
        add_module(toy_model, module_broken)
