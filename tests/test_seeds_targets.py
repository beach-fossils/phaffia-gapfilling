"""Seed and target construction.

The important behaviours to protect are the two that were wrong in the first
version of the pipeline: charged tRNAs must be *substituted* by their amino acid
rather than dropped (dropping them removed the amino-acid requirement from the
target set entirely), and a metabolite must never be both a seed and a target.
"""
from __future__ import annotations

import sys
from pathlib import Path

import cobra
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gapfill.seeds_targets import (  # noqa: E402
    biomass_precursors, blocked_targets, build_seeds, expand_names_to_ids,
    is_trna, read_names, substitute_trna_targets,
)


@pytest.fixture
def trna_model():
    """A model with one aminoacyl-tRNA synthetase and a protein pseudoreaction."""
    model = cobra.Model("trna")
    specs = [
        ("s_0955", "L-alanine", "c"),
        ("s_1583", "tRNA(Ala)", "c"),
        ("s_0404", "Ala-tRNA(Ala)", "c"),
        ("s_0434", "ATP", "c"),
        ("s_0423", "AMP", "c"),
        ("s_0633", "diphosphate", "c"),
        ("s_3717", "protein", "c"),
    ]
    model.add_metabolites(
        [cobra.Metabolite(mid, name=name, compartment=comp) for mid, name, comp in specs]
    )
    aars = cobra.Reaction("r_aars", lower_bound=0, upper_bound=1000)
    model.add_reactions([aars])
    aars.build_reaction_from_string("s_0955 + s_1583 + s_0434 --> s_0404 + s_0423 + s_0633")
    protein = cobra.Reaction("r_4047", lower_bound=0, upper_bound=1000)
    model.add_reactions([protein])
    protein.build_reaction_from_string("s_0404 --> s_3717 + s_1583")
    return model


def test_is_trna_recognises_charged_and_free():
    assert is_trna("Ala-tRNA(Ala)")
    assert is_trna("tRNA(Ala)")
    assert not is_trna("L-alanine")
    assert not is_trna("(3S,3'S)-astaxanthin")



def test_charged_trna_is_substituted_by_its_amino_acid(trna_model):
    precursors = biomass_precursors(trna_model)
    result, substitutions = substitute_trna_targets(trna_model, precursors)
    assert substitutions == {"s_0404": "s_0955"}, "Ala-tRNA should map to L-alanine"
    assert "s_0955" in result, "the amino acid must appear as a target"
    assert "s_0404" not in result, "the charged tRNA must not remain a target"


def test_substitution_ignores_atp_and_free_trna(trna_model):
    """The synthetase's side substrates must not be mistaken for the amino acid."""
    _, substitutions = substitute_trna_targets(trna_model, biomass_precursors(trna_model))
    assert substitutions["s_0404"] not in {"s_0434", "s_0423", "s_0633", "s_1583"}


def test_seeds_are_never_also_targets(trna_model):
    """ATP is a seed, so it must not come back as a target."""
    blocked, _, _ = blocked_targets(trna_model, exclude={"s_0434", "s_0423"})
    assert "s_0434" not in blocked
    assert "s_0423" not in blocked


def test_extra_targets_are_included(trna_model):
    blocked, _, _ = blocked_targets(trna_model, extra_targets={"s_3717": "protein"})
    assert "s_3717" in blocked, "a blocked extra target must be kept"


def test_expand_names_covers_every_compartment():
    model = cobra.Model("m")
    model.add_metabolites([
        cobra.Metabolite("s_0434", name="ATP", compartment="c"),
        cobra.Metabolite("s_0437", name="ATP", compartment="m"),
        cobra.Metabolite("s_0001", name="other", compartment="c"),
    ])
    ids, missing = expand_names_to_ids(model, ["ATP"])
    assert ids == ["s_0434", "s_0437"], "a recycled carrier is seeded per compartment"
    assert missing == []



def test_cofactor_config_is_readable_and_nonempty():
    names = read_names(ROOT / "config" / "cofactor_seeds.tsv")
    assert len(names) > 20
    for required in ("ATP", "NADH", "NADPH", "coenzyme A", "ubiquinone-6"):
        assert required in names


def test_build_seeds_includes_medium_metabolites():
    model = cobra.Model("m")
    glucose_e = cobra.Metabolite("s_0565", name="D-glucose", compartment="e")
    atp_c = cobra.Metabolite("s_0434", name="ATP", compartment="c")
    model.add_metabolites([glucose_e, atp_c])
    exchange = cobra.Reaction("r_1714", lower_bound=-1, upper_bound=1000)
    model.add_reactions([exchange])
    exchange.add_metabolites({glucose_e: -1})
    # No template given: every candidate carrier is seeded (the blunt path).
    seeds, _, decisions = build_seeds(model, {"r_1714": -1.0}, ["ATP"])
    assert set(seeds) == {"s_0565", "s_0434"}
    assert decisions == {}, "no template means no per-carrier decision was made"
