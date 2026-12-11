#!/usr/bin/env python
"""QC the draft and template models -> results/qc/model_report.json.

Reports sizes, growth on the configured medium, what each model can produce,
and which conserved core reactions the draft lost relative to the template.

Usage: python scripts/01_qc_models.py [--config config/config.yaml]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gapfill.config import load_config, setup_logging  # noqa: E402
from gapfill.modelio import (  # noqa: E402
    apply_medium, growth, load_model, max_production, read_medium, relax_ngam,
)

# Biomass macromolecule pools, central metabolites and the carotenoids.
PROBES = {
    "s_3717": "protein pool", "s_3718": "carbohydrate pool", "s_3719": "RNA pool",
    "s_3720": "DNA pool", "s_1096": "lipid pool", "s_0434": "ATP [c]",
    "s_1399": "pyruvate [c]", "s_0066": "acetyl-CoA [c]",
    "s_0745": "geranylgeranyl diphosphate [c]", "m_0117": "beta-carotene",
}

# Conserved enzymes: if the draft lost one, it is almost certainly an orthology
# false negative rather than real biology.
CORE = re.compile(
    r"phosphoglycerate mutase|phosphofructokinase|aldolase|triose-phosphate|"
    r"glyceraldehyde-3-phosphate dehydrogenase|enolase|pyruvate kinase|hexokinase|"
    r"glucose-6-phosphate isomerase|citrate synthase|aconitase|isocitrate dehydrogenase|"
    r"oxoglutarate dehydrogenase|succinate dehydrogenase|fumarase|malate dehydrogenase|"
    r"pyruvate dehydrogenase|ATP synthase|cytochrome-c oxidase|ferrocytochrome-c:oxygen|"
    r"ubiquinol:ferricytochrome|NADH:ubiquinone", re.I,
)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    outdir = cfg.results_dir / "qc"
    outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging(outdir / "01_qc_models.log")

    medium = read_medium(cfg.path("medium"))
    report: dict = {"medium": {"file": cfg.path("medium").name, "open_exchanges": len(medium)},
                    "solver": cfg.solver, "models": {}}
    models = {}

    for tag, key in (("template", "inputs.template_model"), ("draft", "inputs.draft_model")):
        model = load_model(cfg.path(key), cfg.solver)
        models[tag] = model
        apply_medium(model, medium)
        as_is = growth(model, cfg.objective)
        ngam_before = relax_ngam(model, cfg.ngam)
        report["models"][tag] = {
            "file": cfg.path(key).name,
            "reactions": len(model.reactions),
            "metabolites": len(model.metabolites),
            "genes": len(model.genes),
            "compartments": sorted(model.compartments),
            "ngam_lower_bound": ngam_before,
            "growth_as_is": as_is,
            "growth_ngam_relaxed": growth(model, cfg.objective),
            "max_production": {name: max_production(model, mid) for mid, name in PROBES.items()},
        }
        log.info("%s: growth as-is=%.4g, NGAM relaxed=%.4g",
                 tag, as_is, report["models"][tag]["growth_ngam_relaxed"])

    lost = [r for r in models["template"].reactions if r.id not in models["draft"].reactions]
    lost_core = [r for r in lost if CORE.search(r.name)]
    report["draft_vs_template"] = {
        "lost_reactions": len(lost),
        "lost_core_reactions": [
            {"id": r.id, "name": r.name, "gpr": r.gene_reaction_rule,
             "equation": r.build_reaction_string(use_metabolite_names=True)}
            for r in lost_core
        ],
    }
    log.info("draft lost %d template reactions, %d of them core: %s",
             len(lost), len(lost_core), [r.id for r in lost_core])

    (outdir / "model_report.json").write_text(json.dumps(report, indent=2))
    log.info("wrote %s", outdir / "model_report.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
