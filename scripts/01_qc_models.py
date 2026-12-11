#!/usr/bin/env python
"""QC the draft and template models; write results/qc/model_report.md.

Answers: what is in each model, does it grow on the configured medium, which
biomass precursors and carotenoids it can make, and which core reactions the
draft lost relative to the template.

Usage: python scripts/01_qc_models.py [--config config/config.yaml]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import cobra

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from samantha_gf.config import load_config, setup_logging  # noqa: E402
from samantha_gf.modelio import (  # noqa: E402
    apply_medium,
    growth,
    load_model,
    max_production,
    read_medium,
    relax_ngam,
    sha256,
)

# Metabolites worth probing: biomass macromolecule pools and the carotenoids.
PROBES = [
    ("s_3717", "protein pool"),
    ("s_3718", "carbohydrate pool"),
    ("s_3719", "RNA pool"),
    ("s_3720", "DNA pool"),
    ("s_1096", "lipid pool"),
    ("s_0434", "ATP [c]"),
    ("s_1399", "pyruvate [c]"),
    ("s_0066", "acetyl-CoA [c]"),
    ("s_0745", "geranylgeranyl diphosphate [c]"),
    ("m_0117", "beta-carotene"),
    ("m_0118", "torulene"),
]

# Core energy/central-carbon enzymes: if the draft lost one of these, it is
# almost certainly an orthology false negative rather than real biology.
CORE_PATTERN = re.compile(
    r"phosphoglycerate mutase|phosphofructokinase|aldolase|triose-phosphate|"
    r"glyceraldehyde-3-phosphate dehydrogenase|enolase|pyruvate kinase|hexokinase|"
    r"glucose-6-phosphate isomerase|citrate synthase|aconitase|isocitrate dehydrogenase|"
    r"oxoglutarate dehydrogenase|succinate dehydrogenase|fumarase|malate dehydrogenase|"
    r"pyruvate dehydrogenase|ATP synthase|cytochrome-c oxidase|ferrocytochrome-c:oxygen|"
    r"ubiquinol:ferricytochrome|NADH:ubiquinone",
    re.I,
)


def describe(model: cobra.Model, path: Path) -> dict:
    return {
        "file": path.name,
        "sha256": sha256(path)[:16],
        "model_id": model.id,
        "reactions": len(model.reactions),
        "metabolites": len(model.metabolites),
        "genes": len(model.genes),
        "groups": len(model.groups),
        "compartments": dict(sorted(model.compartments.items())),
        "exchanges": len(model.exchanges),
        "reactions_without_gpr": sum(
            1 for r in model.reactions if not r.genes and not r.boundary
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    outdir = cfg.results_dir / "qc"
    outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging(outdir / "01_qc_models.log")

    medium = read_medium(cfg.path("medium"))
    log.info("medium: %d open exchanges, carbon source glucose", len(medium))

    paths = {
        "template": cfg.path("inputs.template_model"),
        "draft": cfg.path("inputs.draft_model"),
    }
    models, stats, probes, growths = {}, {}, {}, {}

    for tag, path in paths.items():
        log.info("loading %s: %s", tag, path.name)
        model = load_model(path, cfg.solver)
        models[tag] = model
        stats[tag] = describe(model, path)

        apply_medium(model, medium)
        as_is = growth(model, cfg.objective)
        old_ngam = relax_ngam(model, cfg.ngam)
        relaxed = growth(model, cfg.objective)
        growths[tag] = {"ngam_lower_bound": old_ngam, "growth_as_is": as_is, "growth_ngam_relaxed": relaxed}
        log.info("%s growth: as-is=%.4g, NGAM relaxed=%.4g", tag, as_is, relaxed)

        probes[tag] = {name: max_production(model, mid) for mid, name in PROBES}

    # Reactions the draft lost relative to the template.
    template, draft = models["template"], models["draft"]
    lost = [r for r in template.reactions if r.id not in draft.reactions]
    lost_core = [r for r in lost if CORE_PATTERN.search(r.name)]
    log.info("draft lost %d template reactions, %d of them core", len(lost), len(lost_core))

    extra = [r.id for r in draft.reactions if r.id not in template.reactions]
    report = {
        "config": {"medium": str(cfg.path("medium")), "solver": cfg.solver, "objective": cfg.objective},
        "models": stats,
        "growth": growths,
        "max_production": probes,
        "draft_vs_template": {
            "lost_reactions": len(lost),
            "lost_core_reactions": [
                {"id": r.id, "name": r.name, "gpr": r.gene_reaction_rule,
                 "equation": r.build_reaction_string(use_metabolite_names=True)}
                for r in lost_core
            ],
            "draft_only_reactions": extra,
        },
    }
    (outdir / "model_report.json").write_text(json.dumps(report, indent=2))

    # Markdown companion, for reading rather than parsing.
    lines = ["# Model QC report", "",
             f"Medium: `{cfg.path('medium').name}` (glucose as only carbon source) · solver: {cfg.solver}", "",
             "## Size and structure", "",
             "| | template | draft |", "|---|---|---|"]
    for key in ("file", "reactions", "metabolites", "genes", "groups", "exchanges", "reactions_without_gpr"):
        lines.append(f"| {key} | {stats['template'][key]} | {stats['draft'][key]} |")
    lines += ["", "## Growth on the medium", "", "| | template | draft |", "|---|---|---|",
              f"| as-is (NGAM ≥ {growths['template']['ngam_lower_bound']:g}) | "
              f"{growths['template']['growth_as_is']:.4g} | {growths['draft']['growth_as_is']:.4g} |",
              f"| NGAM relaxed to 0 | {growths['template']['growth_ngam_relaxed']:.4g} | "
              f"{growths['draft']['growth_ngam_relaxed']:.4g} |",
              "", "## Maximum production (NGAM relaxed)", "",
              "| metabolite | template | draft |", "|---|---|---|"]
    for _, name in PROBES:
        lines.append(f"| {name} | {probes['template'][name]:.4g} | {probes['draft'][name]:.4g} |")
    lines += ["", f"## Core reactions lost by the draft ({len(lost_core)} of {len(lost)} lost)", "",
              "These are conserved enzymes, so their absence is most likely an orthology "
              "false negative. Mitochondrially encoded subunits (COX1/2/3) are a known "
              "blind spot when OrthoFinder is run on a nuclear proteome.", "",
              "| id | name | GPR |", "|---|---|---|"]
    for r in lost_core:
        lines.append(f"| `{r.id}` | {r.name} | `{r.gene_reaction_rule[:70]}` |")
    (outdir / "model_report.md").write_text("\n".join(lines) + "\n")

    log.info("wrote %s", outdir / "model_report.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
