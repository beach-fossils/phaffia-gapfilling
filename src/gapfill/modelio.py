"""Model preparation helpers."""
from __future__ import annotations

import cobra


def add_compartment_to_names(model: cobra.Model) -> int:
    """Append the compartment to every metabolite name, e.g. "ATP" -> "ATP [cytoplasm]".

    The model keeps one metabolite per compartment (s_0434 = ATP in the cytoplasm,
    s_0435 = ATP in the ER) but their names were identical, so the compartment was only
    visible from the SBML attribute. IDs are not changed. Names that already end in their
    own compartment are left as they are. Returns the number of names changed.
    """
    changed = 0
    for met in model.metabolites:
        suffix = f"[{model.compartments.get(met.compartment, met.compartment)}]"
        if met.name.endswith(suffix):
            continue
        met.name = f"{met.name} {suffix}"
        changed += 1
    return changed
