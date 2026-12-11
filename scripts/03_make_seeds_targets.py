#!/usr/bin/env python
"""Build the seed and target sets for gapfilling.

Writes data/processed/{model_seeds.xml,model_targets.xml,seeds.tsv,targets.tsv}
and results/qc/seeds_targets_report.json, which includes a comparison with the
previous MetaCyc target list as an independent check.

Usage: python scripts/03_make_seeds_targets.py [--config config/config.yaml]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gapfill.config import load_config, setup_logging  # noqa: E402
from gapfill.modelio import apply_medium, load_model, read_medium, relax_ngam  # noqa: E402
from gapfill.seeds_targets import (  # noqa: E402
    biomass_precursors, blocked_targets, build_seeds, read_names, write_metabolite_sbml,
)
from gapfill.universal import add_module, load_module  # noqa: E402

# Astaxanthin is deferred on purpose: get the model growing on biomass first,
# then add production as a second phase (--with-astaxanthin).
ASTAXANTHIN_TARGET = {"ax_astax": "(3S,3'S)-astaxanthin"}


def read_previous_mapping(path: Path) -> dict[str, str]:
    """{model_id: metacyc_id} from config/targets_mapped.tsv."""
    mapping: dict[str, str] = {}
    if not path.exists():
        return mapping
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("metacyc_id"):
            continue
        parts = line.split("\t")
        if len(parts) > 1 and parts[1]:
            mapping[parts[1]] = parts[0]
    return mapping


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    parser.add_argument("--with-astaxanthin", action="store_true",
                        help="include the astaxanthin module and target it; "
                             "default is biomass only")
    args = parser.parse_args()

    cfg = load_config(args.config)
    outdir = cfg.root / cfg.get("universal.output_dir")
    outdir.mkdir(parents=True, exist_ok=True)
    qcdir = cfg.results_dir / "qc"
    qcdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging(qcdir / "03_make_seeds_targets.log")

    draft = load_model(cfg.path("inputs.draft_model"), cfg.solver)
    if args.with_astaxanthin:
        # The metabolite must exist in the model the targets are written against.
        add_module(draft, load_module(
            cfg.root / "config" / "astaxanthin_metabolites.tsv",
            cfg.root / "config" / "astaxanthin_module.tsv",
            name="astaxanthin",
        ))

    medium = read_medium(cfg.path("medium"))
    apply_medium(draft, medium)
    relax_ngam(draft, cfg.ngam)

    # The seed set is decided by measuring the curated template: it grows on this
    # medium, so whatever it cannot net-produce is a real conserved moiety.
    # Anything it CAN make must not be seeded, or the corresponding gap in the
    # draft becomes invisible to meneco.
    template = load_model(cfg.path("inputs.template_model"), cfg.solver)
    apply_medium(template, medium)
    relax_ngam(template, cfg.ngam)

    cofactor_names = read_names(cfg.root / "config" / "cofactor_seeds.tsv")
    seeds, missing_cofactors, seed_decisions = build_seeds(
        draft, medium, cofactor_names, template=template, workdir=qcdir / "seedtest"
    )
    write_metabolite_sbml(draft, seeds, outdir / "model_seeds.xml", "model_seeds")

    blocked, producible, trna_subs = blocked_targets(
        draft,
        extra_targets=ASTAXANTHIN_TARGET if args.with_astaxanthin else None,
        exclude=set(seeds),
    )
    write_metabolite_sbml(draft, sorted(blocked), outdir / "model_targets.xml", "model_targets")

    for name, items in (("seeds.tsv", seeds), ("targets.tsv", sorted(blocked))):
        with open(outdir / name, "w") as fh:
            fh.write("metabolite_id\tname\tcompartment\n")
            for mid in items:
                met = draft.metabolites.get_by_id(mid)
                fh.write(f"{mid}\t{met.name}\t{met.compartment}\n")

    previous = read_previous_mapping(cfg.root / "config" / "targets_mapped.tsv")
    all_precursors = biomass_precursors(draft)
    report = {
        "seeds": {
            "total": len(seeds),
            "cofactor_names_requested": len(cofactor_names),
            "cofactor_names_missing": missing_cofactors,
            "seeded_because_template_cannot_make_it":
                sorted(n for n, ok in seed_decisions.items() if not ok),
            "not_seeded_template_makes_it_de_novo":
                sorted(n for n, ok in seed_decisions.items() if ok),
            "why": "meneco ignores stoichiometry, so a moiety that is only recycled "
                   "must be seeded; but seeding one the cell can actually make (ATP) "
                   "hides a real gap, so the decision is measured on the template",
        },
        "targets": {
            "blocked": {mid: name for mid, name in sorted(blocked.items())},
            "already_producible": sorted(producible),
            "charged_trna_substituted": trna_subs,
            "excluded_because_seed": sorted(set(all_precursors) & set(seeds)),
            "why_trna_substituted": "a charged tRNA is regenerated only by the protein "
                                    "pseudoreaction, so it is a closed cycle and can never "
                                    "be a reachable target; the free amino acid is used instead",
        },
        "astaxanthin_included": args.with_astaxanthin,
        "comparison_with_previous_metacyc_run": {
            "previous_mapped_to_model": len(previous),
            "in_both": sorted(set(blocked) & set(previous)),
            "previous_only": sorted(set(previous) - set(blocked)),
        },
    }
    (qcdir / "seeds_targets_report.json").write_text(json.dumps(report, indent=2))
    log.info("seeds=%d targets=%d (overlap with previous run: %d)",
             len(seeds), len(blocked), len(set(blocked) & set(previous)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
