#!/usr/bin/env python
"""Step 2 - curate and gapfill the draft with biomeneco.

Follows biomeneco's own entry point (MenecoRunner.read_model_and_run_gap_filling) step by step:

  1. the model biomeneco reads (biomeneco_inputs/model.xml) = the draft with the medium from step 1
     and maintenance (NGAM) relaxed to 0, because the draft cannot make ATP and would otherwise
     be infeasible for BioISO and FBA. Validation (step 3) restores it.
  2. create_trnas_reactions  - sinks for the free tRNAs released by the protein reaction
  3. create_sink             - one per cofactor in data/processed/sinks.csv
  4. identify_seeds          - from the open exchange reactions and the sinks
  5. identify_targets        - BioISO on the biomass reaction: what the draft cannot produce
  6. GapFiller.from_folder   - with the R. toruloides GEM as universal model
  7. GapFiller.run           - meneco: minimal completion, then biomeneco's own checks

Writes results/<run_id>/: biomeneco_inputs/ (the four files biomeneco reads: model.xml,
model_seeds.xml, model_targets.xml, universal_model.xml), biomeneco_outputs/ (gapfilled_model.xml,
gapfilling_report.json) and manifest.json.

Usage: python scripts/02_run_biomeneco.py [--run-id ID] [--config config/config.yaml]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import cobra

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gapfill.config import load_config, setup_logging  # noqa: E402


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


def read_csv(path: Path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh))


def git_head(path: Path) -> str:
    def run(*args):
        return subprocess.run(["git", "-C", str(path), *args], capture_output=True, text=True).stdout.strip()
    head = run("rev-parse", "--short", "HEAD") or "unknown"
    return head + ("-dirty" if run("status", "--porcelain", "--untracked-files=no") else "")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    parser.add_argument("--run-id", default="biomass")
    args = parser.parse_args()
    cfg = load_config(args.config)

    import gap_filling_dl
    from gap_filling_dl.biomeneco.gapfiller import GapFiller
    from gap_filling_dl.biomeneco.model import Model
    biomeneco_repo = Path(gap_filling_dl.__file__).resolve().parents[2]

    run_dir = cfg.results_dir / args.run_id
    processing, output = run_dir / "biomeneco_inputs", run_dir / "biomeneco_outputs"
    processing.mkdir(parents=True, exist_ok=True)
    output.mkdir(parents=True, exist_ok=True)
    processed = cfg.root / "data/processed"
    objective = cfg.get("model.objective")
    log = setup_logging(cfg.log_file)

    # 1. the model biomeneco reads -------------------------------------------------------------
    draft = cobra.io.read_sbml_model(str(cfg.path("prepared.draft_model")))
    medium = read_csv(processed / "medium.csv")
    for exchange in draft.exchanges:
        exchange.lower_bound = 0.0
    for row in medium:
        draft.reactions.get_by_id(row["exchange_id"]).lower_bound = float(row["lower_bound"])
    ngam = draft.reactions.get_by_id(cfg.get("model.ngam"))
    ngam_lower_bound = ngam.lower_bound
    ngam.lower_bound = 0.0
    cobra.io.write_sbml_model(draft, str(processing / "model.xml"))

    # 2-5. MenecoRunner: seeds and targets -------------------------------------------------------
    started = time.time()
    model = Model(cobra.io.read_sbml_model(str(processing / "model.xml")), objective_function_id=objective)
    model.create_trnas_reactions(cfg.get("model.protein_pool_name"))
    sinks = read_csv(processed / "sinks.csv")
    for row in sinks:
        model.create_sink(row["metabolite_id"])
    model.identify_seeds()
    model.identify_targets(solver=cfg.solver)
    model.to_sbml("model", str(processing), targets=True, seeds=True)

    # 6-7. GapFiller -------------------------------------------------------------------------------
    gap_filler = GapFiller.from_folder(
        str(processing), str(output),
        temporary_universal_model=cfg.get("biomeneco.temporary_universal_model"),
        objective_function_id=objective,
        max_solutions=cfg.get("biomeneco.max_solutions"),
        universal_model_path=str(cfg.path("prepared.template_model")),
        compartmentalised_universal=cfg.get("biomeneco.compartmentalised_universal"),
        protein_id=cfg.get("model.protein_pool_name"),
        cofactors_path=str(processed / "cofactors.json"),
    )
    gap_filler.run(optimize=False, write_to_file=True)

    manifest = {
        "run_id": args.run_id,
        "finished_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "seconds": round(time.time() - started),
        "biomeneco": {"repository": str(biomeneco_repo), "commit": git_head(biomeneco_repo)},
        "project_commit": git_head(cfg.root),
        "inputs_sha256": {str(p.relative_to(cfg.root)): sha256(p) for p in (
            cfg.path("inputs.draft_model"), cfg.path("inputs.template_model"),
            cfg.path("inputs.seeds"), cfg.path("inputs.artefacts"), cfg.path("manual_mapping"),
            processed / "medium.csv", processed / "sinks.csv", processed / "cofactors.json")},
        "parameters": {
            "objective_function_id": objective,
            "protein_id": cfg.get("model.protein_pool_name"),
            "max_solutions": cfg.get("biomeneco.max_solutions"),
            "compartmentalised_universal": cfg.get("biomeneco.compartmentalised_universal"),
            "temporary_universal_model": cfg.get("biomeneco.temporary_universal_model"),
            "solver": cfg.solver,
            "ngam_relaxed_from": ngam_lower_bound,
        },
        "counts": {
            "medium_exchanges": len(medium),
            "cofactor_sinks": len(sinks),
            "seeds": len(model.seeds or []),
            "targets": len(model.targets or []),
            "unproducible_targets": len(gap_filler.unproducible or []),
            "never_producible_targets": len(gap_filler.never_producible or []),
            "minimal_completion_reactions": len(gap_filler.minimal_completion or []),
            "completions": len(gap_filler.all_completions or []),
            "positive_solutions": len(gap_filler.positive_solutions or []),
        },
    }
    (run_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))
    log.info("gapfill done in %s s | %s", manifest["seconds"], manifest["counts"])
    return 0


if __name__ == "__main__":   # required: biomeneco starts worker processes (macOS re-imports this file)
    raise SystemExit(main())
