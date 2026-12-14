"""tests for translating metacyc ids (seeds.txt, artefacts.txt) into model metabolites."""
import cobra

from gapfill.mapping import MetaNetX, Translator, split_ids


def test_split_ids():
    assert split_ids("OH;OXONIUM;WATER") == ["OH", "OXONIUM", "WATER"]   # the model joins ids with ';'
    assert split_ids(["A", "B;C"]) == ["A", "B", "C"]
    assert split_ids(None) == []


def toy_translator():
    water = cobra.Metabolite("s_1", name="H2O", compartment="c")
    water.annotation["metacyc.compound"] = "OH;WATER"
    amm = cobra.Metabolite("s_2", name="ammonium", compartment="c")
    amm.annotation["metanetx.chemical"] = "MNXM_OLD"                      # renamed since in metanetx
    glc_c = cobra.Metabolite("s_3", name="D-glucose", compartment="c")
    glc_e = cobra.Metabolite("s_4", name="D-glucose", compartment="e")
    model = cobra.Model("toy")
    model.add_metabolites([water, amm, glc_c, glc_e])
    mnx = MetaNetX(metacyc_to_mnx={"AMMONIUM": "MNXM_OLD_NEW", "FE+3": "MNXM_FE"},
                   renamed={"MNXM_OLD": "MNXM_OLD_NEW"})
    manual = {"GLC": ("D-glucose", "anomer"), "FE+3": (None, "different oxidation state")}
    return Translator(model, mnx, manual)


def test_translation_order():
    t = toy_translator()
    assert [m.id for m in t.translate("WATER")[0]] == ["s_1"] and t.translate("WATER")[1] == "metacyc"
    assert [m.id for m in t.translate("AMMONIUM")[0]] == ["s_2"] and t.translate("AMMONIUM")[1] == "metanetx"
    assert {m.id for m in t.translate("GLC")[0]} == {"s_3", "s_4"}        # manual, by name
    assert t.translate("FE+3")[0] == [] and t.translate("FE+3")[1].startswith("manual: not mapped")
    assert t.translate("NOT-A-THING") == ([], "not in MetaNetX")


def test_same_name_everywhere():
    t = toy_translator()
    glc_c = t.model.metabolites.get_by_id("s_3")
    assert [m.id for m in t.same_name_everywhere([glc_c])] == ["s_3", "s_4"]
