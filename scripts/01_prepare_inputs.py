#!/usr/bin/env python
"""Step 1 - prepare biomeneco's inputs from your files.

  seeds.txt     -> data/processed/medium.csv   which draft exchange reactions to open, and how far
  artefacts.txt -> data/processed/sinks.csv    cofactors assumed available (biomeneco 'sinks')
  both          -> data/processed/unmatched.csv  everything that could not be used, with the reason
  draft, template -> data/processed/draft.xml, template.xml   compartment added to metabolite
                                                 names ("ATP" -> "ATP [cytoplasm]"); ids unchanged
  biomeneco's utilities/cofactors.json (KEGG ids)
                -> data/processed/cofactors.json  the same cofactors in model ids, for biomeneco's
                                                 own additional-seed step

MetaCyc ids are translated to draft metabolites by gapfill.mapping (manual decisions first,
then the model's own MetaCyc annotations, then MetaNetX). The draft's network is not changed:
a medium compound is used only if the draft already has an exchange reaction for it.

Usage: python scripts/01_prepare_inputs.py [--config config/config.yaml]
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
from gapfill.mapping import MetaNetX, Translator, read_manual, split_ids  # noqa: E402
from gapfill.modelio import add_compartment_to_names  # noqa: E402


def first_column(path: Path) -> list[str]:
    return [line.split("\t")[0].strip() for line in path.read_text().splitlines() if line.strip()]


def write_csv(path: Path, header: list[str], rows: list[list]) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()
    cfg = load_config(args.config)
    out = cfg.root / "data/processed"
    out.mkdir(parents=True, exist_ok=True)
    log = setup_logging(out / "01_prepare_inputs.log")

    draft = cobra.io.read_sbml_model(str(cfg.path("inputs.draft_model")))
    translator = Translator(draft, MetaNetX.load(cfg.path("metanetx.dir")),
                            read_manual(cfg.path("manual_mapping")))
    medium_cfg = cfg.get("medium")
    unmatched: list[list] = []

    # --- medium -------------------------------------------------------------------------
    medium: dict[str, list] = {}   # exchange id -> row
    for metacyc_id in first_column(cfg.path("inputs.seeds")):
        if metacyc_id in medium_cfg["exclude"]:
            unmatched.append(["seeds.txt", metacyc_id, "excluded: not glucose (only carbon source)"])
            continue
        mets, method = translator.translate(metacyc_id)
        if not mets:
            unmatched.append(["seeds.txt", metacyc_id, method])
            continue
        exchanges = [r for m in mets if m.compartment == "e" for r in m.reactions if r.boundary]
        if not exchanges:
            where = sorted({m.compartment for m in mets})
            unmatched.append(["seeds.txt", metacyc_id,
                              f"in the draft ({mets[0].name}, compartments {where}) but no uptake "
                              "reaction: not modelled as a medium component"])
            continue
        if metacyc_id in medium_cfg["glucose"]:
            bound, role = -medium_cfg["glucose_uptake"], "carbon source"
        elif metacyc_id in medium_cfg["vitamins"]:
            bound, role = -medium_cfg["vitamin_uptake"], "vitamin (trace)"
        else:
            bound, role = -medium_cfg["other_uptake"], "not limiting"
        for exchange in exchanges:
            met = next(iter(exchange.metabolites))
            if exchange.id in medium:              # e.g. three glucose anomers -> one exchange
                medium[exchange.id][4] += f",{metacyc_id}"
                continue
            medium[exchange.id] = [exchange.id, met.id, met.name, bound, metacyc_id, method, role]
    write_csv(out / "medium.csv",
              ["exchange_id", "metabolite_id", "name", "lower_bound", "metacyc_ids", "method", "role"],
              sorted(medium.values()))

    # --- sinks (cofactors assumed available) ------------------------------------------------
    sinks: dict[str, list] = {}
    all_compartments = cfg.get("sinks")["all_compartments"]
    for metacyc_id in first_column(cfg.path("inputs.artefacts")):
        mets, method = translator.translate(metacyc_id)
        if not mets:
            unmatched.append(["artefacts.txt", metacyc_id, method])
            continue
        mets = translator.same_name_everywhere(mets) if all_compartments else \
            [m for m in mets if m.compartment == "c"]
        for met in mets:
            sinks.setdefault(met.id, [met.id, met.name, met.compartment, metacyc_id, method])
    write_csv(out / "sinks.csv", ["metabolite_id", "name", "compartment", "metacyc_id", "method"],
              sorted(sinks.values()))

    write_csv(out / "unmatched.csv", ["file", "metacyc_id", "reason"], unmatched)

    # --- biomeneco's cofactor list, in model ids ----------------------------------------------
    # biomeneco keys cofactors.json by KEGG compound id. Its additional-seed step looks the
    # cofactors up among the universal model's metabolites, so they are translated through the
    # universal (= template) model's own kegg.compound annotations, in every compartment.
    template = cobra.io.read_sbml_model(str(cfg.path("inputs.template_model")))
    kegg_cofactors = json.loads((cfg.path("biomeneco.path") / "utilities/cofactors.json").read_text())
    by_kegg: dict[str, list[str]] = {}
    for met in template.metabolites:
        for kegg in split_ids(met.annotation.get("kegg.compound")):
            by_kegg.setdefault(kegg, []).append(met.id)
    cofactors = {mid: pathways for kegg, pathways in kegg_cofactors.items()
                 for mid in by_kegg.get(kegg, [])}
    (out / "cofactors.json").write_text(json.dumps(cofactors, indent=1, sort_keys=True))
    matched = [k for k in kegg_cofactors if k in by_kegg]

    log.info("medium: %d exchange reactions opened (%d from seeds.txt entries)",
             len(medium), sum(len(r[4].split(",")) for r in medium.values()))
    log.info("sinks: %d metabolites (%d cofactors, all compartments=%s)",
             len(sinks), len({r[1] for r in sinks.values()}), all_compartments)
    log.info("not used: %d entries, see %s", len(unmatched), out / "unmatched.csv")

    # --- models with the compartment in metabolite names (after translation, which matches
    #     on the original names) ----------------------------------------------------------------
    # the draft inherited the r. toruloides name and taxonomy from its template
    draft.name = cfg.get("organism.name")
    draft.annotation["taxonomy"] = cfg.get("organism.ncbi_taxid")
    for name, model in (("draft", draft), ("template", template)):
        changed = add_compartment_to_names(model)
        cobra.io.write_sbml_model(model, str(out / f"{name}.xml"))
        log.info("%s: compartment added to %d metabolite names -> %s", name, changed, out / f"{name}.xml")
    log.info("biomeneco cofactors: %d of %d KEGG ids found in the template -> %d model metabolites; "
             "not in the template: %s", len(matched), len(kegg_cofactors), len(cofactors),
             sorted(set(kegg_cofactors) - set(matched)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
