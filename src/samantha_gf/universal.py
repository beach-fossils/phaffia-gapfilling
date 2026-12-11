"""Build the universal (candidate-reaction) model and the astaxanthin module.

Two distinct things live here, and the difference matters scientifically:

* `build_template_universal` — candidate reactions for *gapfilling*. These are
  reactions the curated template has and the draft lost; meneco chooses among
  them. Nothing here is asserted to be true of Phaffia.
* `load_astaxanthin_module` / `add_module` — reactions *asserted* to be present,
  added unconditionally because astaxanthin biosynthesis is absent from the
  template and so cannot be discovered by gapfilling.
"""
from __future__ import annotations

import csv
import logging
from dataclasses import dataclass
from pathlib import Path

import cobra

logger = logging.getLogger(__name__)

GAPFILL_SOURCE_KEY = "gapfill_source"


def _rows(path: str | Path) -> list[dict[str, str]]:
    """Read a tab-separated config table, skipping `#` comments and blank lines."""
    with open(path) as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def build_template_universal(
    template: cobra.Model, draft: cobra.Model, model_id: str = "universal_tier1"
) -> cobra.Model:
    """Reactions present in `template` but absent from `draft`, as a standalone model.

    Metabolites and compartments are carried over unchanged, so the result shares
    the draft's namespace exactly and needs no ID mapping. Each reaction is tagged
    `gapfill_source=template` so the provenance of anything added later is known.
    """
    candidates = [r for r in template.reactions if r.id not in draft.reactions]
    universal = cobra.Model(model_id)
    universal.add_reactions([r.copy() for r in candidates])
    for rxn in universal.reactions:
        rxn.annotation[GAPFILL_SOURCE_KEY] = "template"
    universal.compartments = {
        c: template.compartments.get(c, c)
        for c in {m.compartment for m in universal.metabolites}
    }
    logger.info(
        "universal tier1: %d reactions, %d metabolites, %d compartments",
        len(universal.reactions), len(universal.metabolites), len(universal.compartments),
    )
    return universal


@dataclass
class Module:
    """A hand-curated set of metabolites and reactions to add to a model."""

    metabolites: list[dict[str, str]]
    reactions: list[dict[str, str]]
    name: str = "module"


def load_module(metabolites_tsv: str | Path, reactions_tsv: str | Path, name: str) -> Module:
    return Module(metabolites=_rows(metabolites_tsv), reactions=_rows(reactions_tsv), name=name)


def add_module(model: cobra.Model, module: Module) -> list[str]:
    """Add `module` to `model` in place. Returns the ids of the added reactions.

    Raises ValueError if any reaction is not mass- and charge-balanced, so a
    typo in the curated table cannot silently create a mass-generating loop.
    """
    new_mets = []
    for row in module.metabolites:
        mid = row["metabolite_id"]
        if mid in model.metabolites:
            logger.warning("module metabolite %s already in model, reusing it", mid)
            continue
        met = cobra.Metabolite(
            mid,
            name=row["name"],
            formula=row["formula"] or None,
            charge=int(row["charge"]) if row.get("charge") else None,
            compartment=row["compartment"],
        )
        if row.get("metacyc"):
            met.annotation["metacyc.compound"] = row["metacyc"]
        new_mets.append(met)
    model.add_metabolites(new_mets)

    added: list[str] = []
    for row in module.reactions:
        rid = row["reaction_id"]
        if rid in model.reactions:
            raise ValueError(f"module reaction {rid} already exists in model")
        rxn = cobra.Reaction(
            rid,
            name=row["name"],
            lower_bound=float(row["lower_bound"]),
            upper_bound=float(row["upper_bound"]),
        )
        model.add_reactions([rxn])
        rxn.build_reaction_from_string(row["equation"])
        if row.get("gpr"):
            rxn.gene_reaction_rule = row["gpr"]
        rxn.annotation[GAPFILL_SOURCE_KEY] = f"curated:{module.name}"
        if row.get("ec"):
            rxn.annotation["ec-code"] = row["ec"]
        added.append(rid)

    unbalanced = {}
    for rid in added:
        rxn = model.reactions.get_by_id(rid)
        if rxn.boundary:
            continue  # a demand/sink is unbalanced by construction
        imbalance = rxn.check_mass_balance()
        if imbalance:
            unbalanced[rid] = imbalance
    if unbalanced:
        raise ValueError(f"module {module.name} has unbalanced reactions: {unbalanced}")

    logger.info("module %s: added %d reactions, %d metabolites (all balanced)",
                module.name, len(added), len(new_mets))
    return added
