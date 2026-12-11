#!/usr/bin/env python
"""Run gapfilling with biomeneco's GapFiller.

biomeneco's `GapFiller.from_folder` is deliberately not used: it copies the
bundled KEGG universal model, clones it into every compartment and prunes it by
KEGG pathway. Our candidate model is already in the draft's own namespace and
already compartmentalised, so the GapFiller is constructed directly and only the
meneco solving path is exercised.

Writes results/<run_id>/: gapfilled_model.xml, gapfilling_report.json,
manifest.json, run.log.

Usage: python scripts/04_run_gapfill.py --run-id tier1_ax [--max-solutions 20]
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import cobra

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gapfill.config import load_config, setup_logging  # noqa: E402
from gapfill.modelio import apply_medium, growth, load_model, read_medium, relax_ngam  # noqa: E402
from gapfill.universal import add_module, load_module  # noqa: E402


def git_head(repo: Path) -> str:
    """Short HEAD of `repo`, marked -dirty if the tree has changes.

    Kept because biomeneco is actively being patched on a branch: without it
    there is no way to tell which version of the tool produced a result.
    """
    try:
        head = subprocess.run(["git", "-C", str(repo), "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(repo), "status", "--porcelain"],
                               capture_output=True, text=True, check=True).stdout.strip()
        return head + ("-dirty" if dirty else "")
    except Exception:
        return "unknown"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    parser.add_argument("--run-id", default=None, help="results/<run_id>/; default: timestamp")
    parser.add_argument("--max-solutions", type=int, default=None)
    parser.add_argument("--no-astaxanthin-module", action="store_true",
                        help="gapfill for growth only, leaving the curated module out")
    parser.add_argument("--force-core", action="store_true",
                        help="restore config/forced_core_reactions.tsv to the draft "
                             "before gapfilling; see that file for why each one's "
                             "absence is an orthology artefact rather than biology")
    args = parser.parse_args()

    cfg = load_config(args.config)
    run_id = args.run_id or datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_dir = cfg.results_dir / run_id
    processing = run_dir / "processing"
    processing.mkdir(parents=True, exist_ok=True)
    log = setup_logging(run_dir / "run.log")

    max_solutions = args.max_solutions or int(cfg.get("gapfill.max_solutions", 50))
    medium = read_medium(cfg.path("medium"))

    draft = load_model(cfg.path("inputs.draft_model"), cfg.solver)

    forced: list[str] = []
    if args.force_core:
        template = load_model(cfg.path("inputs.template_model"), cfg.solver)
        rows = [ln.split("\t")[0].strip()
                for ln in (cfg.root / "config" / "forced_core_reactions.tsv").read_text().splitlines()
                if ln.strip() and not ln.lstrip().startswith("#") and not ln.startswith("reaction_id")]
        forced = [rid for rid in rows if rid not in draft.reactions]
        draft.add_reactions([template.reactions.get_by_id(rid).copy() for rid in forced])
        log.info("forced %d curated core reactions into the draft: %s", len(forced), forced)

    module_reactions: list[str] = []
    if not args.no_astaxanthin_module:
        module_reactions = add_module(draft, load_module(
            cfg.root / "config" / "astaxanthin_metabolites.tsv",
            cfg.root / "config" / "astaxanthin_module.tsv",
            name="astaxanthin",
        ))

    apply_medium(draft, medium)
    ngam_before = relax_ngam(draft, cfg.ngam)
    draft.objective = cfg.objective
    log.info("input model: %d reactions, growth=%.4g (NGAM relaxed from %g)",
             len(draft.reactions), growth(draft), ngam_before)

    model_path = processing / "model.xml"
    cobra.io.write_sbml_model(draft, str(model_path))

    processed = cfg.root / cfg.get("universal.output_dir")
    universal_path = processed / "universal_tier1.xml"
    seeds_path = processed / "model_seeds.xml"
    targets_path = processed / "model_targets.xml"
    for required in (universal_path, seeds_path, targets_path):
        if not required.exists():
            log.error("missing %s - run scripts 02 and 03 first", required)
            return 2

    from gap_filling_dl.biomeneco.gapfiller import GapFiller
    from gap_filling_dl.biomeneco.model import Model

    gap_filler = GapFiller(model_path=str(model_path),
                           universal_model_path=str(universal_path),
                           results_path=str(run_dir),
                           max_solutions=max_solutions)
    gap_filler.seeds_path = str(seeds_path)
    gap_filler.targets_path = str(targets_path)
    # biomeneco's Model subclass: create_sink/create_demand live there and are
    # called from add_reactions_to_model.
    gap_filler.original_model = Model.from_sbml(str(model_path), cfg.objective)
    gap_filler.universal_model = Model.from_sbml(str(universal_path))

    log.info("running meneco: %d candidates, max_solutions=%d",
             len(gap_filler.universal_model.reactions), max_solutions)
    started = time.time()
    try:
        report = gap_filler.run(optimize=False, write_to_file=True)
    except Exception:
        log.exception("gapfilling failed")
        (run_dir / "manifest.json").write_text(
            json.dumps({"run_id": run_id, "status": "failed"}, indent=2))
        raise
    elapsed = time.time() - started

    manifest = {
        "run_id": run_id,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(elapsed, 1),
        "status": "ok",
        "biomeneco_git_head": git_head(cfg.root / cfg.get("gapfill.biomeneco_path")),
        "parameters": {
            "objective": cfg.objective,
            "ngam_relaxed_from": ngam_before,
            "max_solutions": max_solutions,
            "solver": cfg.solver,
            "astaxanthin_module": not args.no_astaxanthin_module,
            "astaxanthin_module_reactions": module_reactions,
            "forced_core_reactions": forced,
        },
        "counts": {
            "candidate_reactions": len(gap_filler.universal_model.reactions),
            "unproducible_targets": len(getattr(gap_filler, "unproducible", []) or []),
            "never_producible_targets": len(getattr(gap_filler, "never_producible", []) or []),
            "minimal_completion_size": len(getattr(gap_filler, "minimal_set", []) or []),
            "completions_found": len(getattr(gap_filler, "all_completions", []) or []),
        },
    }
    (run_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))
    if isinstance(report, dict):
        (run_dir / "gapfilling_report.json").write_text(json.dumps(report, indent=2, default=str))
    log.info("finished in %.1f s; counts: %s", elapsed, manifest["counts"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
