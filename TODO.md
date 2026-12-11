# TODO: Gapfilling the Phaffia draft with biomeneco

**Goal:** gapfill the Phaffia draft (`data/output_orthofinder_…phaffia_genes (1).sbml`) so it grows on the defined medium. Every compartment must be kept (the previous m2m/MetaCyc run lost them), and each added reaction must be traceable and justified.

The inputs are described in [`data/README.md`](data/README.md).
Legend: `[ ]` todo · `[~]` in progress · `[x]` done · `(?)` needs a decision

---

## Ground rules (engineering practices for this project)

- **Raw data is immutable.** `data/raw/` is read-only and gets checksums. Derived files go to `data/interim/` and `data/processed/`; run outputs go to `results/<run_id>/`.
- **Everything is a script.** Notebooks are for exploration only. Pipeline steps are numbered CLI scripts (`scripts/01_…py`) that each read config and write outputs. Re-running a step gives the same result.
- **One config file** (`config/config.yaml`) holds paths, the medium, the solver, the universal-model tier and the random seed. No hard-coded paths in code.
- **Pinned environment** (`environment.yml` + a lock file). biomeneco needs old versions: cobra ~0.26, pandas 1.5, numpy 1.23, which means Python 3.10. The system Python 3.14 will not work.
- **biomeneco is a dependency, not a copy.** It's cloned at `./biomeneco`, with our changes on our own branch (`feat/namespace-agnostic`), installed with `pip install -e`. We call it from our scripts instead of copying its code. Each change is a small commit, and could go upstream as a PR.
- **Version control:** run `git init` for this project. `biomeneco/` is excluded (or added as a submodule), and so are large and generated files (`results/`, `data/interim/`). Small commits with meaningful messages.
- **Provenance:** every run writes a `run_manifest.json` with the git SHAs (ours + biomeneco), config, input checksums, solver and package versions, and database versions (MetaCyc 23.0, MetaNetX release).
- **Tests:** `pytest` covering ID mapping, model-integrity invariants and a tiny toy gapfill that runs in seconds. Run before every real run.
- **Logging, not print.** Use the `logging` module, with one log file per run.
- **Decisions are written down** in the "Decision log" at the bottom of this file.

---

## Phase 0: Project setup
- [x] `git init`, add `.gitignore` (results/, data/interim/, *.lp, __pycache__, .DS_Store, biomeneco/)
- [x] Reorganise the folders (approved 2026-12-11):
  ```
  config/  data/raw/  data/interim/  data/processed/  scripts/  src/gapfill/  tests/  results/  biomeneco/
  ```
- [x] Move the raw inputs to `data/raw/` (made read-only), rename: draft → `phaffia_draft.sbml`, template → `rhto_gem_v1.3.0.sbml`, csv → `previous_m2m_solution.tsv`; write `data/raw/SHA256SUMS`. Raw files are not in git (only README + checksums)
- [x] Clone biomeneco, branch `gap_filler_model` → `./biomeneco` (HEAD `1fa80ff`)
- [x] Create the branch `feat/namespace-agnostic` in `./biomeneco`
- [~] Write `environment.yml` (done; env being created; memote left out because it may conflict with cobra 0.26, use a separate env for it): python=3.10, cobra 0.26.x, meneco 2.0.2, clingo, gurobipy, bioservices, BioISO (from git), pytest, pyyaml. Then `pip install -e ./biomeneco`
- [ ] Check Gurobi works in the new env. Today gurobipy 13.0.1 is only in conda env `ymsa_pcsec`; `GRB_LICENSE_FILE=~/gurobi.lic`
- [ ] Smoke test: run biomeneco's own `tests/` with its KEGG example to confirm the install works before changing anything

## Phase 1: Understand and sanitise the draft
- [ ] Script `01_inspect_models.py` → `results/qc/model_report.md` (sizes, compartments, annotation coverage, blocked reactions, dead-end metabolites)
- [ ] Explain why the draft is infeasible: NGAM `r_4046` LB = 3.39 with no ATP production. Decide how NGAM is handled during gapfilling (set LB = 0, then restore it for validation)
- [x] Define the **medium** in `config/medium.tsv`: glucose is the only carbon source, plus the template's mineral uptakes (NH4+, O2, Pi, SO4, H2O, H+, Fe2+, K, Na). The other carbon sources in `seeds.txt` are deliberately left out
- [ ] Check the gene IDs: the draft has `RHTO_*` genes. No OrthoFinder table is available, so treat the draft's gene list as given; revisit in Phase 6

## Phase 2: ID mapping — NOT NEEDED (resolved 2026-12-11)
No MetaNetX table and no translation code were built, because none are required.
The draft was produced *from* the template by orthology and is a strict subset of
it: 0 reactions and 0 metabolites in the draft are absent from the template. Draft
and universal model are therefore already one namespace (`r_xxxx`/`s_xxxx`, same
14 compartments), so nothing is translated anywhere in the pipeline.

The one translation that exists is `config/targets_mapped.tsv`: 37 of the 38
MetaCyc targets from the previous run mapped to model ids via the model's own
`metacyc.compound` annotations plus name matching. It is used **only** to
cross-check against that run (27 of 29 current targets agree) and is not part of
the pipeline. An ID table would only have been needed if the universal model had
stayed KEGG-based, as biomeneco's bundled one is.

## Phase 3: Universal model (?) decision needed, see the options below
- [ ] Build `data/processed/universal_tier1.xml` from the template (the 546 reactions missing from the draft, plus all their metabolites)
- [ ] ~~(optional) `universal_tier2.xml`~~ deferred, not in scope: add yeast-GEM reactions that aren't in the template (same namespace)
- [ ] ~~(optional) `universal_tier3.xml`~~ deferred, not in scope: MetaCyc (padmet) or KEGG (biomeneco's universal) reactions converted to model IDs through MNX. Include only fully mapped reactions, placed in the compartment where their metabolites already exist, otherwise `c`. Tag them `source=metacyc`
- [ ] Each universal reaction gets an annotation `gapfill_source` (template / yeast-GEM / metacyc / kegg) so the origin of every added reaction is known

## Phase 4: Make biomeneco namespace-agnostic (on `feat/namespace-agnostic`)
Changes needed; each is a commit with a test:
- [ ] `UTILITIES_PATH`: hard-coded per OS → constructor argument / config
- [ ] `MenecoRunner.py`: OS branch (crashes on macOS) → `argparse` CLI; stop `rmtree` deleting the results folder without asking
- [ ] Compartments: from `metabolite.compartment`, not `id.split("__")`; make it possible to skip `clone_model()` when the universal model is already compartmentalised
- [ ] Transport hub: hard-coded `'cytop'` → parameter (`c`)
- [ ] Remove KEGG-specific regexes (`^C\d{5}__`) and `lstrip("M_")`/`lstrip("C_")` bugs (they strip characters, not prefixes)
- [ ] Protein convention `e-Protein` → configurable biomass/pseudoreaction IDs (`r_4041`, `r_4047`…)
- [ ] Pruning the universal model with KEGG pathways → use the model's own groups, or turn pruning off
- [ ] Solver: allow `gurobi` (today only `cplex`/`glpk`)
- [ ] Accept user-supplied seeds/targets (mapped from Phase 2) as well as BioISO-derived ones
- [ ] `from_folder` file checks (`if not model_file:` never triggers) → `Path.exists()`

## Phase 5: Run gapfilling with biomeneco  — PHASE A: GROWTH ONLY
Decision 2026-12-11: biomeneco is the engine; astaxanthin is deferred until the
model grows. `scripts/04_run_gapfill.py --run-id <id> [--no-astaxanthin-module]`

- [x] Patch biomeneco so it imports and runs on this namespace (7 fixes, branch
      `feat/namespace-agnostic`; see its git log)
- [x] Pin clingo 5.6.2 — clingo 5.8 prints `Answer: 1 (Time: ...)` and clyngor
      does `int()` on it, which breaks *any* meneco run
- [x] First run (`results/tier1_ax`): meneco completed, 26/29 targets
      reconstructable, 17 sensible biosynthetic reactions added, but **no growth**
- [x] Diagnose why: seeding ATP made the energetic gap invisible, and
      protein/carbohydrate/mannan were "never producible" because free tRNAs
      were not seeded, so nothing forced glycolysis to be repaired
- [x] Fix the seed rule: seed a carrier only if the **curated template cannot
      net-produce it** (it grows on this medium, so whatever it cannot make is a
      genuine conserved moiety). Measured result: seed NAD(H), NADP(H), CoA,
      acetyl-CoA, thioredoxin, ubiquinone/ubiquinol, cytochrome c, biotin and the
      20 free tRNAs; do **not** seed ATP/ADP/AMP, NTPs, FAD/FMN, glutathione,
      SAM/SAH, PLP. Seeds 132 -> 89; overlap with the previous MetaCyc target
      list rose from 7 to 27
- [x] Re-run with corrected seeds (`results/biomass_v2`): 27/29 reconstructable,
      only 2 never-producible, 17 biosynthetic reactions added
- [x] Strip the artificial `Sk_`/`DM_` sinks before measuring anything. The first
      run's astaxanthin flux of 0.2 came entirely from an artificial ATP sink
      (`Sk_s_2840`); the honest value was 0
- [x] Establish that meneco cannot close the energetic gap, with evidence: on the
      curated *growing* template, all 50 candidate carriers including ATP are
      topologically unproducible, so ATP must be a seed and the gap is invisible
- [x] `scripts/05_finish_stoichiometric.py`: verified minimal MILP completion
      over the same candidates. **Model grows: 0.0700 with full maintenance
      (template 0.0740)**, 0 blocked biomass precursors, no artificial sinks
- [x] **RETRACTED (2026-12-11): "complete with the reactions the template uses".**
      I proposed selecting candidates by whether the template carries flux through
      them, because it reproduced the template's fluxes exactly. That exactness was
      the tell, and the user spotted it: it is circular. The template needs 448
      reactions to grow, 414 are already in the draft, and the 34 "template-active
      candidates" are precisely the rest - so draft+34 contains every reaction the
      template uses. Growth is then forced to equal the template's and pFBA returns
      the same distribution. It selects the answer using the answer, and produces an
      *R. toruloides* model with a Phaffia label. Reverted; not in the code.
- [ ] **(?) DECISION: what to do about phosphoglycerate mutase (`r_0893`).** The minimal
      completion is not the biologically correct one: it repaired ATP supply via
      respiration and left out phosphoglycerate mutase `r_0893` because that was
      one reaction cheaper. In the resulting model **pyruvate kinase and enolase
      carry exactly zero flux** and carbon reaches the TCA cycle via the pentose
      phosphate pathway — not what a glucose-grown yeast does.
      Gapfilling will never add it, because once respiration is repaired the
      network does not *need* it - it is only needed for a realistic flux
      distribution, which is not what the objective measures. So it is a curation
      call, and it should rest on evidence: does the Phaffia genome contain a PGM
      gene? The template's GPR is an OR over three genes (RHTO_04793 /
      RHTO_07535 / RHTO_07773) and no free-living yeast lacks this step, so its
      absence from the draft is far more likely an orthology artefact. Checking
      that one gene is cheap and decisive, unlike checking all 24.
- [ ] Keep every completion, not just the first; compare the 20 enumerated ones

## Phase 5b: astaxanthin (the model now grows, so this is live)
- [~] Re-run with `--with-astaxanthin`; the module and its tests already exist
- [ ] Report max astaxanthin flux and the growth/production trade-off
- [ ] Decide then whether astaxanthin goes into the biomass equation; that needs
      a measured content (mg/g DW) for the strain and condition

## Known structural limitation of this design (read before interpreting results)
The universal model IS the curated *R. toruloides* GEM, so gapfilling can only
ever restore *R. toruloides* reactions. The final model is therefore
"*R. toruloides* minus what orthology removed, plus what gapfilling restored".
Genuinely Phaffia-specific biology can enter only by curation - which is exactly
what the astaxanthin module is. This was a deliberate trade-off (it is why no ID
mapping is needed and why compartments are always right), but it means the model
should not be presented as an independent reconstruction of Phaffia metabolism.

The current result is nevertheless a real, non-circular one: 28 template-active
reactions are absent from it, so its growth is not forced to match, and 487 of
2184 shared reactions (22%) carry a different flux.

## Phase 6: Validate and compare
- [ ] FBA on the medium with NGAM restored: μ > 0, and compare with the template (0.074)
- [ ] Each added reaction: its source, whether it has a gene rule in the template, and a Phaffia ortholog check (BLAST / OrthoFinder with relaxed thresholds?)
- [ ] Compare with the previous 62-reaction MetaCyc solution through the mapping table
- [x] Phaffia-specific biology the template can't supply: astaxanthin. Built as a
      hand-curated module (`config/astaxanthin_module.tsv`): the X. dendrorhous
      CrtS/CrtR route beta-carotene -> echinenone -> 3-hydroxyechinenone ->
      phoenicoxanthin -> astaxanthin, mass/charge balanced, with tests. Note the
      upstream pathway to beta-carotene is already in the draft (t_0002-t_0008)
- [ ] MEMOTE report for the draft and the gapfilled model
- [ ] Write the gapfilled model to `data/processed/phaffia_gapfilled.xml` with a run manifest

---

## Universal model options (decision for Phase 3)

| # | Option | + | − |
|---|---|---|---|
| 1 | **Template only** (rhto-GEM, 546 candidate reactions) | Same IDs and 14 compartments, so no mapping is needed. Curated, mass/charge balanced, correct transports. The draft is an exact subset, so it's guaranteed to grow (the template does) | Circular: it can only put back what orthology removed, and finds nothing new for Phaffia. Small search space, so meneco may simply re-add whole blocks |
| 2 | **Template + yeast-GEM** (and other yeast-GEM-namespace models) | Same namespace (rhto-GEM was built from yeast-GEM), curated, compartmentalised. Almost free to merge | Still Saccharomyces-centred; Phaffia is a basidiomycete like *R. toruloides*, not like *S. cerevisiae* |
| 3 | **Template + MetaCyc** (padmet → MNX → `s_`) | Big biochemical search space; reuses what you already have | Compartment-free (the earlier problem); generic classes; unbalanced reactions; only fully mapped reactions can be used |
| 4 | **biomeneco's KEGG universal** (11k reactions, cloned into each compartment) | It's what biomeneco was built for | Needs KEGG↔`s_` mapping; ~19% of model metabolites have no KEGG ID (lipids, pseudo-metabolites); cloning into 14 compartments gives ~160k mostly fake reactions |
| 5 | **MetaNetX / ModelSEED universal** | Broadest, already cross-referenced | Huge, noisy, still has to be placed in compartments |

**Recommendation: tiered (1 → 2 → 3).** Tier 1 alone probably makes the draft grow, and every reaction it adds is curated and correctly compartmentalised. The larger sources are only used for targets tier 1 can't fix. Meneco minimises the *number* of reactions, not a weighted cost, so the tiers have to be run in order rather than given weights.

Note: being highly curated is exactly what makes the template a good *first* universal model. The risk isn't quality, it's bias: the gapfilled model will look like *R. toruloides*. Phase 6 (ortholog check of the added reactions) is what makes up for that.

---

## Open questions
- [x] Which universal model? → tier 1 only (curated rhto-GEM)
- [x] Medium → minimal glucose (`config/medium.tsv`)
- [x] OrthoFinder table → not available
- [ ] Should the astaxanthin / Phaffia-specific pathways be in scope now or later?
- [ ] Should our biomeneco changes go upstream (PR to BioSystemsUM) or stay on a fork?

## Decision log
| Date | Decision | Why |
|---|---|---|
| 2026-12-11 | Don't convert the draft to KEGG IDs; adapt biomeneco to the model's namespace | KEGG conversion is lossy (~19% of metabolites unmapped) and loses the compartments |
| 2026-12-11 | Use MetaNetX as the ID-mapping hub | 100% of model metabolites have an MNX ID; it links MetaCyc ↔ KEGG ↔ BiGG |
| 2026-12-11 | Clone biomeneco into `./biomeneco`, install with `pip install -e`, change it on a branch | Keeps our changes separate and reviewable |
| 2026-12-11 | Universal model = curated rhto-GEM v1.3.0 only (tier 1) | The user's decision: curated, same IDs and compartments; the draft is a subset of it |
| 2026-12-11 | Seeds = minimal glucose medium only | The user's decision; it matches the template's default uptakes |
| 2026-12-11 | Solver = Gurobi 13.0.1 | A license is already on this machine |
| 2026-12-11 | Defaults (can be revisited): astaxanthin pathway later; biomeneco changes stay on a local branch, upstream PR decided later; run both mapped and BioISO targets | No user input needed to start |
| 2026-12-11 | biomeneco is the engine; fix its inputs rather than replace it | The user's decision. A stoichiometric MILP would be easier but this is the tool the project is built around |
| 2026-12-11 | Growth first, astaxanthin second | The user's decision. No point optimising production in a model that cannot grow |
| 2026-12-11 | Seed a carrier only if the curated template cannot net-produce it | Seeding ATP hid the real defect (missing phosphoglycerate mutase) and produced a non-growing gapfilled model |
| 2026-12-11 | clingo pinned to 5.6.2 (conda-forge) | clingo 5.8's `Answer: N (Time: Xs)` line breaks clyngor's parser, so meneco cannot run at all |
| 2026-12-11 | Verify every MILP proposal by rebuilding the model | A big-M formulation with default integrality tolerance let binaries at y=1e-8 license 1e-5 of flux; that trace broke a cofactor deadlock and faked growth. The unverified answer (3 reactions) gave zero growth when rebuilt |
| 2026-12-11 | Solve the completion with maintenance ENFORCED | Solving with NGAM relaxed gave the cheapest barely-growing model (0.0117), which then could not pay the 3.39 ATP maintenance at all. With NGAM enforced: 0.0700 |
