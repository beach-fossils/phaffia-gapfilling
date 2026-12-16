#!/usr/bin/env python
"""Step 3 - finalise biomeneco's result.

Takes biomeneco's gapfilled model as it is, restores maintenance (NGAM, relaxed during
gapfilling) and reports what was added. Nothing biomeneco decided is changed.

Writes results/<run_id>/: final_model.xml, added_reactions.csv, summary.json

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
from gapfill.config import load_config, setup_logging  # noqa: E402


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
    log = setup_logging(cfg.log_file)

    draft = cobra.io.read_sbml_model(str(cfg.path("prepared.draft_model")))
    template = cobra.io.read_sbml_model(str(cfg.path("prepared.template_model")))
    model = cobra.io.read_sbml_model(str(run_dir / "biomeneco_outputs/gapfilled_model.xml"))
    model.solver = cfg.solver
    model.objective = cfg.get("model.growth")

    # medium exactly as biomeneco saw it
    with open(cfg.root / "data/processed/medium.csv") as fh:
        medium = list(csv.DictReader(fh))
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
    with open(run_dir / "added_reactions.csv", "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["reaction_id", "name", "equation", "compartments", "in_template",
                         "template_gene_rule", "genome_evidence"])
        for r in sorted(added, key=lambda x: x.id):
            base = r.id.removesuffix("_universal")
            rule = template.reactions.get_by_id(base).gene_reaction_rule if base in template.reactions else ""
            writer.writerow([r.id, r.name, r.build_reaction_string(use_metabolite_names=True),
                             ";".join(sorted(r.compartments)), base in template.reactions, rule, "pending"])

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
    log.info("finalise: %d reactions added by biomeneco | growth %s",
             summary["reactions_added"], summary["growth"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
