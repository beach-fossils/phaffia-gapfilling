#!/usr/bin/env python
"""Step 3 - finalise biomeneco's result.

Takes biomeneco's gapfilled model as it is, restores maintenance (NGAM, relaxed during
gapfilling) and reports what was added. Nothing biomeneco decided is changed.

Writes results/<run_id>/: final_model.xml, added_reactions.tsv, summary.json

Usage: python scripts/03_finalise.py [--run-id biomass]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import cobra

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gapfill.config import load_config  # noqa: E402


def growth(model):
    value = model.slim_optimize()
    return 0.0 if value != value else round(value, 6)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    parser.add_argument("--run-id", default="biomass")
    args = parser.parse_args()
    cfg = load_config(args.config)
    run_dir = cfg.results_dir / args.run_id

    draft = cobra.io.read_sbml_model(str(cfg.path("prepared.draft_model")))
    template = cobra.io.read_sbml_model(str(cfg.path("prepared.template_model")))
    model = cobra.io.read_sbml_model(str(run_dir / "biomeneco/gapfilled_model.xml"))
    model.solver = cfg.solver
    model.objective = cfg.get("model.growth")

    # medium exactly as biomeneco saw it
    with open(cfg.root / "data/processed/medium.tsv") as fh:
        medium = list(csv.DictReader(fh, delimiter="\t"))
    for exchange in model.exchanges:
        exchange.lower_bound = 0.0
    for row in medium:
        model.reactions.get_by_id(row["exchange_id"]).lower_bound = float(row["lower_bound"])

    ngam = model.reactions.get_by_id(cfg.get("model.ngam"))
    ngam_value = draft.reactions.get_by_id(cfg.get("model.ngam")).lower_bound
    ngam.lower_bound = 0.0
    growth_relaxed = growth(model)
    ngam.lower_bound = ngam_value
    growth_restored = growth(model)

    # sinks/demands biomeneco kept (artificial supplies or drains)
    artificial = [r for r in model.reactions if r.id.startswith(("Sk_", "DM_"))]
    with model:
        for r in artificial:
            r.bounds = (0.0, 0.0)
        growth_without_artificial = growth(model)

    added = [r for r in model.reactions if r.id not in draft.reactions and r not in artificial]
    with open(run_dir / "added_reactions.tsv", "w") as fh:
        fh.write("reaction_id\tname\tequation\tcompartments\tin_template\ttemplate_gene_rule\tgenome_evidence\n")
        for r in sorted(added, key=lambda x: x.id):
            base = r.id.removesuffix("_universal")
            rule = template.reactions.get_by_id(base).gene_reaction_rule if base in template.reactions else ""
            fh.write(f"{r.id}\t{r.name}\t{r.build_reaction_string(use_metabolite_names=True)}\t"
                     f"{','.join(sorted(r.compartments))}\t{base in template.reactions}\t{rule}\tpending\n")

    cobra.io.write_sbml_model(model, str(run_dir / "final_model.xml"))
    summary = {
        "reactions_added": len(added),
        "artificial_sinks_and_demands_kept_by_biomeneco": sorted(r.id for r in artificial),
        "growth": {
            "ngam_relaxed": growth_relaxed,
            "ngam_restored": growth_restored,
            "ngam_restored_without_artificial_sinks": growth_without_artificial,
        },
        "ngam_lower_bound": ngam_value,
    }
    (run_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
