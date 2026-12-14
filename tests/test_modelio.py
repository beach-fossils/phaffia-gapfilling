"""tests for adding the compartment to metabolite names."""
import cobra

from gapfill.modelio import add_compartment_to_names


def test_add_compartment_to_names():
    model = cobra.Model("toy")
    model.add_metabolites([cobra.Metabolite("s_1", name="ATP", compartment="c"),
                           cobra.Metabolite("s_2", name="PI [endoplasmic reticulum]", compartment="er")])
    model.compartments = {"c": "cytoplasm", "er": "endoplasmic reticulum"}
    assert add_compartment_to_names(model) == 1                       # the second one already had it
    assert model.metabolites.s_1.name == "ATP [cytoplasm]"
    assert model.metabolites.s_2.name == "PI [endoplasmic reticulum]"
    assert add_compartment_to_names(model) == 0                       # running twice changes nothing
