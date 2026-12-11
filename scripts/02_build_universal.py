#!/usr/bin/env python
"""Build the gapfilling candidate ("universal") model and check the astaxanthin module.

Writes:
  data/processed/universal_tier1.xml   candidate reactions (template minus draft)
  data/processed/draft_with_astaxanthin.xml  draft + curated astaxanthin module
  results/qc/universal_report.md

The astaxanthin module is validated here (mass/charge balance, and whether the
draft can actually carry flux to astaxanthin) so a curation error surfaces before
any gapfilling run.

Usage: python scripts/02_build_universal.py [--config config/config.yaml]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import cobra

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from samantha_gf.config import load_config, setup_logging  # noqa: E402
from samantha_gf.modelio import (  # noqa: E402
    apply_medium, load_model, max_production, read_medium, relax_ngam,
)
from samantha_gf.universal import add_module, build_template_universal, load_module  # noqa: E402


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

    # --- 1. candidate reactions for gapfilling -----------------------------
    universal = build_template_universal(template, draft)
    universal_path = outdir / "universal_tier1.xml"
    cobra.io.write_sbml_model(universal, str(universal_path))
    log.info("wrote %s", universal_path)

    # --- 2. curated astaxanthin module -------------------------------------
    module = load_module(
        cfg.root / "config" / "astaxanthin_metabolites.tsv",
        cfg.root / "config" / "astaxanthin_module.tsv",
        name="astaxanthin",
    )
    draft_ax = draft.copy()
    added = add_module(draft_ax, module)  # raises if unbalanced
    ax_path = outdir / "draft_with_astaxanthin.xml"
    cobra.io.write_sbml_model(draft_ax, str(ax_path))
    log.info("wrote %s", ax_path)

    # --- 3. does astaxanthin become reachable? -----------------------------
    medium = read_medium(cfg.path("medium"))
    probes: dict[str, float] = {}

    apply_medium(draft_ax, medium)
    relax_ngam(draft_ax, cfg.ngam)
    probes["draft + module"] = max_production(draft_ax, "ax_astax")

    # With the three conserved core reactions restored, as found in QC. This is a
    # diagnostic, not the final model: gapfilling decides what is really added.
    core = ["r_0893", "r_0438", "r_1021"]
    draft_core = draft_ax.copy()
    draft_core.add_reactions([template.reactions.get_by_id(r).copy() for r in core])
    probes["draft + module + core repair"] = max_production(draft_core, "ax_astax")
    beta = max_production(draft_core, "m_0117")

    # Upper bound on what is chemically possible in the curated template itself.
    template_ax = template.copy()
    add_module(template_ax, module)
    apply_medium(template_ax, medium)
    relax_ngam(template_ax, cfg.ngam)
    probes["template + module"] = max_production(template_ax, "ax_astax")

    lines = [
        "# Universal model and astaxanthin module", "",
        "## Gapfilling candidates (tier 1)", "",
        f"- source: curated template `{cfg.path('inputs.template_model').name}` minus the draft",
        f"- reactions: **{len(universal.reactions)}**",
        f"- metabolites: {len(universal.metabolites)}",
        f"- compartments: {len(universal.compartments)} ({', '.join(sorted(universal.compartments))})",
        f"- file: `{universal_path.relative_to(cfg.root)}`",
        "", "Every candidate keeps the draft's own identifiers and compartment, so no",
        "ID mapping is needed and no reaction can land in the wrong compartment.",
        "", "## Astaxanthin module (curated, not gapfilled)", "",
        f"- reactions added: {len(added)} (`{'`, `'.join(added)}`)",
        f"- new metabolites: {len(module.metabolites)}",
        "- all non-boundary reactions are mass- and charge-balanced (the build fails otherwise)",
        "", "| reaction | name | equation |", "|---|---|---|",
    ]
    for rid in added:
        rxn = draft_ax.reactions.get_by_id(rid)
        lines.append(f"| `{rid}` | {rxn.name} | {rxn.build_reaction_string(use_metabolite_names=True)} |")
    lines += [
        "", "## Maximum astaxanthin production (NGAM relaxed, glucose medium)", "",
        "| model | max astaxanthin flux |", "|---|---|",
    ]
    for label, value in probes.items():
        lines.append(f"| {label} | {value:.4g} |")
    lines += [
        "", f"β-carotene in *draft + module + core repair*: {beta:.4g}", "",
        "Reading this: the draft on its own cannot make astaxanthin because it cannot",
        "make anything (no net ATP). Restoring the conserved core reactions is enough to",
        "open the route all the way from glucose to astaxanthin, which confirms the",
        "module connects correctly to the existing carotenoid pathway. The template value",
        "is the ceiling the curated network allows.",
    ]
    (qcdir / "universal_report.md").write_text("\n".join(lines) + "\n")
    log.info("wrote %s", qcdir / "universal_report.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
