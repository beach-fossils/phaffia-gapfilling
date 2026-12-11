#!/usr/bin/env python
"""Close the energetic gap biomeneco cannot see, stoichiometrically.

WHY THIS STEP EXISTS: meneco reasons topologically and requires every reactant
of a reaction to be producible before that reaction can fire. ATP is a reactant
of the reactions that make ATP, so ATP can never bootstrap itself and must be
given as a seed - this was measured, not assumed: on the curated template, which
grows, all 50 candidate carriers including ATP come back topologically
unproducible (results/qc/seeds_targets_report.json). Once ATP is an assumption,
an energetic gap such as a missing phosphoglycerate mutase is invisible to
meneco, because nothing in the topology needs repairing.

So this script takes biomeneco's completion as the starting point and asks a
Gurobi MILP for the smallest set of *remaining* candidates that makes the model
grow. biomeneco still does the biosynthetic gapfilling; this only finishes the
job it cannot do by construction.

Writes results/<run_id>/final/: phaffia_gapfilled.xml and summary.json.

Usage: python scripts/05_finish_stoichiometric.py --run-id biomass_v2
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import cobra

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gapfill.config import load_config, setup_logging  # noqa: E402
from gapfill.modelio import apply_medium, growth, load_model, read_medium, relax_ngam  # noqa: E402
from gapfill.stoichiometric import minimal_completion  # noqa: E402

ARTIFICIAL_PREFIXES = ("Sk_", "DM_")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    parser.add_argument("--run-id", required=True, help="an existing results/<run_id>")
    parser.add_argument("--min-growth", type=float, default=0.01,
                        help="growth the completion must reach and verify")
    parser.add_argument("--relax-ngam", action="store_true",
                        help="solve with maintenance switched off; by default the "
                             "completion must grow while paying the real NGAM, "
                             "otherwise it only barely grows and cannot pay it")
    parser.add_argument("--keep-artificial", action="store_true",
                        help="keep biomeneco's Sk_/DM_ sinks instead of removing them")
    args = parser.parse_args()

    cfg = load_config(args.config)
    run_dir = cfg.results_dir / args.run_id
    gapfilled = run_dir / "gapfilled_model.xml"
    if not gapfilled.exists():
        print(f"no gapfilled model at {gapfilled}; run scripts/04 first")
        return 2
    outdir = run_dir / "final"
    outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging(outdir / "05_finish.log")

    medium = read_medium(cfg.path("medium"))
    model = load_model(gapfilled, cfg.solver)
    draft = load_model(cfg.path("inputs.draft_model"), cfg.solver)
    universal = cobra.io.read_sbml_model(
        str(cfg.root / cfg.get("universal.output_dir") / "universal_tier1.xml")
    )

    from_meneco = [r.id for r in model.reactions if r.id not in draft.reactions]

    # biomeneco adds Sk_/DM_ sinks for its seeds. They make the model look
    # viable by letting it absorb or emit metabolites for free, so growth and any
    # production number measured with them is not meaningful.
    artificial = [r.id for r in model.reactions if r.id.startswith(ARTIFICIAL_PREFIXES)]
    if artificial and not args.keep_artificial:
        model.remove_reactions(
            [model.reactions.get_by_id(r) for r in artificial], remove_orphans=False
        )
        log.info("removed %d artificial sinks/demands: %s", len(artificial), artificial)

    apply_medium(model, medium)
    # The model written by script 04 already has NGAM relaxed, so read the real
    # bound from the untouched draft rather than from this model.
    original_ngam = draft.reactions.get_by_id(cfg.ngam).lower_bound
    if args.relax_ngam:
        relax_ngam(model, cfg.ngam)
    else:
        # Require a completion that grows *while* paying maintenance. Solving
        # with NGAM relaxed yields the cheapest barely-growing model, which then
        # cannot pay the 3.39 ATP maintenance cost at all.
        model.reactions.get_by_id(cfg.ngam).lower_bound = original_ngam
    model.objective = cfg.objective
    before = growth(model)
    log.info("growth after biomeneco (artificial sinks removed): %.4g", before)

    added_by_milp: list[str] = []
    if before <= 1e-9:
        # Candidates meneco did not use. biomeneco renames a clashing id to
        # "<id>_universal", so compare against that too.
        used = {r.id for r in model.reactions} | {
            r.id.removesuffix("_universal") for r in model.reactions
        }
        remaining = [r.copy() for r in universal.reactions if r.id not in used]
        log.info("asking Gurobi MILP for a minimal completion from %d remaining candidates",
                 len(remaining))
        donor = cobra.Model("remaining_candidates")
        donor.add_reactions(remaining)
        added_by_milp, verified_growth = minimal_completion(
            model, donor, cfg.objective, min_growth=args.min_growth
        )
        if added_by_milp:
            model.add_reactions(
                [donor.reactions.get_by_id(rid).copy() for rid in added_by_milp]
            )
            log.info("MILP added %d verified reactions (growth %.4g): %s",
                     len(added_by_milp), verified_growth, added_by_milp)
        else:
            log.error("no verified stoichiometric completion found")

    model.reactions.get_by_id(cfg.ngam).lower_bound = 0.0
    after_relaxed = growth(model)
    model.reactions.get_by_id(cfg.ngam).lower_bound = original_ngam
    after_restored = growth(model)
    log.info("growth: NGAM relaxed=%.4g, NGAM restored to %g=%.4g",
             after_relaxed, original_ngam, after_restored)

    cobra.io.write_sbml_model(model, str(outdir / "phaffia_gapfilled.xml"))
    summary = {
        "run_id": args.run_id,
        "reactions_total": len(model.reactions),
        "added_by_biomeneco": sorted(r for r in from_meneco
                                     if not r.startswith(ARTIFICIAL_PREFIXES)),
        "artificial_removed": artificial if not args.keep_artificial else [],
        "added_by_stoichiometric_milp": added_by_milp,
        "growth": {
            "after_biomeneco_only": before,
            "final_ngam_relaxed": after_relaxed,
            "final_ngam_restored": after_restored,
            "ngam_lower_bound_restored": original_ngam,
            "template_reference": 0.0739851,
        },
        "solved_with_ngam": 0.0 if args.relax_ngam else original_ngam,
        "min_growth_required": args.min_growth,
        "note": "meneco cannot find energetic gaps because ATP must be a seed; "
                "the MILP step closes only that.",
    }
    (outdir / "summary.json").write_text(json.dumps(summary, indent=2))
    log.info("wrote %s", outdir / "summary.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
