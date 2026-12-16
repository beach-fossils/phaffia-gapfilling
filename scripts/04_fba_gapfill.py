#!/usr/bin/env python
"""Step 4 - FBA-based gapfilling on top of biomeneco's solution.

biomeneco only checks that metabolites can be reached; this step asks cobra's standard
gapfiller for the smallest set of missing template reactions with which the model actually
grows (biomass + energy cost, maintenance on, no free supplies). Every answer is verified
by rebuilding the model.

It asks for a few equally small answers to show whether the choice is forced; the first is the
one used, the others are recorded.

Writes results/<run_id>/: final_model_fba.xml, fba_gapfill.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import cobra
import pandas as pd
from cobra.flux_analysis.gapfilling import GapFiller

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gapfill.config import load_config, setup_logging  # noqa: E402

MIN_GROWTH_FRACTION = 0.5   # must grow at least half as fast as the template on the same medium
ALTERNATIVES = 3            # ask for this many equally small answers, to see if the choice is forced


def prepare(model, medium, cfg):
    model.solver = cfg.solver
    model.objective = cfg.get("model.growth")
    for exchange in model.exchanges:
        exchange.lower_bound = 0.0
    for row in medium.itertuples():
        model.reactions.get_by_id(row.exchange_id).lower_bound = row.lower_bound
    return model


def growth(model):
    value = model.slim_optimize()
    return 0.0 if value != value else value


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-id", default="biomass")
    args = parser.parse_args()
    cfg = load_config()
    run_dir = cfg.results_dir / args.run_id
    log = setup_logging(cfg.log_file)
    medium = pd.read_csv(cfg.root / "data/processed/medium.csv")

    template = prepare(cobra.io.read_sbml_model(str(cfg.path("prepared.template_model"))), medium, cfg)
    model = prepare(cobra.io.read_sbml_model(str(run_dir / "final_model.xml")), medium, cfg)
    for r in model.reactions:                       # biomeneco's free supplies: closed
        if r.id.startswith(("Sk_", "DM_")):
            r.bounds = (0.0, 0.0)
    min_growth = MIN_GROWTH_FRACTION * growth(template)

    candidates = cobra.Model("candidates")
    candidates.add_reactions([r.copy() for r in template.reactions if r.id not in model.reactions])
    log.info("growth now %.4g; required %.4g; candidates %d",
             growth(model), min_growth, len(candidates.reactions))

    filler = GapFiller(model, candidates, lower_bound=min_growth, demand_reactions=False,
                       integer_threshold=1e-9)
    filler.model.solver.configuration.tolerances.integrality = 1e-9
    solutions = filler.fill(iterations=ALTERNATIVES)

    rows = []
    for i, solution in enumerate(solutions, start=1):
        ids = sorted(r.id for r in solution)
        with model:                                   # verify on a clean rebuild
            model.add_reactions([template.reactions.get_by_id(x).copy() for x in ids])
            verified = growth(model)
        for x in ids:
            rows.append((i, x, template.reactions.get_by_id(x).name,
                         template.reactions.get_by_id(x).gene_reaction_rule, round(verified, 5)))
        log.info("alternative %d of %d: %d reactions, verified growth %.4g%s",
                 i, ALTERNATIVES, len(ids), verified, "  <- used" if i == 1 else "")
    table = pd.DataFrame(rows, columns=["solution", "reaction", "name", "template_gene_rule", "verified_growth"])
    table["genome_evidence"] = "pending"
    table.to_csv(run_dir / "fba_gapfill.csv", index=False)

    good = table[table.verified_growth >= min_growth * (1 - 1e-6)]
    if good.empty:
        log.error("no verified solution")
        return 1
    chosen = good[good.solution == good.solution.min()].reaction.tolist()
    model.add_reactions([template.reactions.get_by_id(x).copy() for x in chosen])
    cobra.io.write_sbml_model(model, str(run_dir / "final_model_fba.xml"))
    log.info("wrote final_model_fba.xml: biomeneco's model + %d reactions, growth %.4g",
             len(chosen), growth(model))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
