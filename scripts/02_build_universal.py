#!/usr/bin/env python
"""Build the gapfilling candidate model and validate the astaxanthin module.

Writes data/processed/universal_tier1.xml (template minus draft),
data/processed/draft_with_astaxanthin.xml, and results/qc/universal_report.json.

The astaxanthin module is validated here - mass/charge balance, and whether
astaxanthin can actually carry flux - so a curation error surfaces before any
gapfilling run.

Usage: python scripts/02_build_universal.py [--config config/config.yaml]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import cobra

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gapfill.config import load_config, setup_logging  # noqa: E402
from gapfill.modelio import apply_medium, load_model, max_production, read_medium, relax_ngam  # noqa: E402
from gapfill.universal import add_module, build_template_universal, load_module  # noqa: E402

# Found by scripts/01: conserved reactions the draft lost. Used here only as a
# diagnostic, to show the astaxanthin route connects once ATP production works.
CORE_REPAIR = ["r_0893", "r_0438", "r_1021"]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    outdir = cfg.root / cfg.get("universal.output_dir")
    outdir.mkdir(parents=True, exist_ok=True)
    qcdir = cfg.results_dir / "qc"
    qcdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging(qcdir / "02_build_universal.log")

    template = load_model(cfg.path("inputs.template_model"), cfg.solver)
    draft = load_model(cfg.path("inputs.draft_model"), cfg.solver)

    universal = build_template_universal(template, draft)
    universal_path = outdir / "universal_tier1.xml"
    cobra.io.write_sbml_model(universal, str(universal_path))

    module = load_module(
        cfg.root / "config" / "astaxanthin_metabolites.tsv",
        cfg.root / "config" / "astaxanthin_module.tsv",
        name="astaxanthin",
    )
    draft_ax = draft.copy()
    added = add_module(draft_ax, module)  # raises ValueError if unbalanced
    cobra.io.write_sbml_model(draft_ax, str(outdir / "draft_with_astaxanthin.xml"))

    medium = read_medium(cfg.path("medium"))
    apply_medium(draft_ax, medium)
    relax_ngam(draft_ax, cfg.ngam)

    repaired = draft_ax.copy()
    repaired.add_reactions([template.reactions.get_by_id(r).copy() for r in CORE_REPAIR])

    template_ax = template.copy()
    add_module(template_ax, module)
    apply_medium(template_ax, medium)
    relax_ngam(template_ax, cfg.ngam)

    report = {
        "universal_tier1": {
            "source": "curated template minus draft",
            "file": str(universal_path.relative_to(cfg.root)),
            "reactions": len(universal.reactions),
            "metabolites": len(universal.metabolites),
            "compartments": sorted(universal.compartments),
        },
        "astaxanthin_module": {
            "reactions": [
                {"id": rid,
                 "name": draft_ax.reactions.get_by_id(rid).name,
                 "equation": draft_ax.reactions.get_by_id(rid).build_reaction_string(
                     use_metabolite_names=True)}
                for rid in added
            ],
            "new_metabolites": [m["metabolite_id"] for m in module.metabolites],
            "all_balanced": True,  # add_module raises otherwise
        },
        "max_astaxanthin": {
            "draft_plus_module": max_production(draft_ax, "ax_astax"),
            "draft_plus_module_plus_core_repair": max_production(repaired, "ax_astax"),
            "template_plus_module": max_production(template_ax, "ax_astax"),
        },
        "max_beta_carotene_after_core_repair": max_production(repaired, "m_0117"),
        "core_repair_used_for_diagnostic": CORE_REPAIR,
    }
    (qcdir / "universal_report.json").write_text(json.dumps(report, indent=2))
    log.info("max astaxanthin: %s", report["max_astaxanthin"])
    log.info("wrote %s", qcdir / "universal_report.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
