"""tests for the changes that let biomeneco work with non-kegg ids (see CHANGES.md)."""
import json

import cobra
from cobra import Metabolite, Reaction

from gap_filling_dl.biomeneco.gapfiller import GapFiller
from gap_filling_dl.biomeneco.model import Model
from gap_filling_dl.biomeneco.utils import metabolite_compartment, strip_sbml_prefix, write_metabolites_to_sbml


def toy_biomass_model():
    # biomass = atp (plain metabolite, in many reactions) + protein (pool, made by one reaction)
    m = cobra.Model("toy")
    atp, adp, aa_trna, trna, prot = (Metabolite(i, name=n, compartment="c") for i, n in
                                     [("atp_c", "ATP"), ("adp_c", "ADP"), ("aatrna_c", "Ala-tRNA"),
                                      ("trna_c", "tRNA"), ("prot_c", "protein")])
    bio, prot_rxn, use1, use2 = Reaction("bio"), Reaction("prot_rxn"), Reaction("use1"), Reaction("use2")
    m.add_reactions([bio, prot_rxn, use1, use2])
    bio.add_metabolites({atp: -1, prot: -1, adp: 1})
    prot_rxn.add_metabolites({aa_trna: -1, prot: 1, trna: 1})
    use1.add_metabolites({atp: -1, adp: 1})
    use2.add_metabolites({adp: -1, atp: 1})
    return m


def test_plain_metabolite_is_not_a_pool():
    # atp is in 4 reactions: plain metabolite, even though its id is not kegg-style
    model = Model(toy_biomass_model(), objective_function_id="bio")
    model.get_pre_precursors()
    assert model.pre_precursors["atp_c"] == []
    assert [m.id for m in model.pre_precursors["prot_c"]] == ["aatrna_c"]


def test_trna_sinks_skip_the_protein_pool():
    # the pool is called "protein", not "e-Protein": it must still get no sink
    model = Model(toy_biomass_model(), objective_function_id="bio")
    model.create_trnas_reactions(protein_id="protein")
    sinks = {r.id for r in model.reactions if r.id.startswith("Sk_")}
    assert sinks == {"Sk_trna_c"}


def test_prefix_and_compartment_helpers():
    assert strip_sbml_prefix("M_m_0117", "M_") == "m_0117"
    assert strip_sbml_prefix("s_0434", "M_") == "s_0434"
    assert metabolite_compartment(Metabolite("C00002__cytop", compartment="C_cytop")) == "cytop"   # kegg: suffix
    assert metabolite_compartment(Metabolite("s_0434", compartment="c")) == "c"                    # other: attribute


def test_cofactor_seeds_with_model_ids(tmp_path):
    # universal model with one pathway: x + nad -> y + nadh. x can never be produced,
    # so nad (a cofactor of that pathway, listed by model id) should become an extra seed
    u = cobra.Model("universal")
    x, y, nad, nadh = (Metabolite(i, compartment="c") for i in ["x_c", "y_c", "nad_c", "nadh_c"])
    r = Reaction("r1")
    u.add_reactions([r])
    r.add_metabolites({x: -1, nad: -1, y: 1, nadh: 1})
    u.add_groups([cobra.core.Group("pw", members=[r])])

    write_metabolites_to_sbml("model_seeds.xml", str(tmp_path), [("y_c", "c")])
    (tmp_path / "cofactors.json").write_text(json.dumps({"nad_c": ["pw"]}))

    cobra.io.write_sbml_model(u, str(tmp_path / "universal.xml"))   # gapfiller reads it on creation
    gf = GapFiller(model_path=str(tmp_path / "universal.xml"), universal_model_path=str(tmp_path / "universal.xml"),
                   results_path=str(tmp_path), max_solutions=1)
    gf.universal_model = Model(u)
    gf.seeds_path = str(tmp_path / "model_seeds.xml")
    gf.cofactors_path = str(tmp_path / "cofactors.json")
    gf.never_producible = {"M_x_c"}
    gf.identify_additional_seeds(None, None)
    assert {m.id for m in gf.additional_seeds} == {"nad_c"}
