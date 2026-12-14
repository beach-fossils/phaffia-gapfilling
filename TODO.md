# Gapfilling the Phaffia draft with biomeneco: plan v2

**Goal.** Use biomeneco, run as it was designed, to curate and gapfill the Phaffia draft
(`data/raw/phaffia_draft.sbml`).
- **Phase A:** grow on minimal glucose medium.
- **Phase B:** produce astaxanthin.

**Status (2026-12-11).** Plan v1 is abandoned (see *History* at the bottom). Plan v2 is
decided (below); its implementation has not started.

---

## Good practices (each one is a lesson from v1)

1. **Adapt the data to the tool, not the tool to the data.** Translate the model into the
   tool's convention at the boundary, run the tool unchanged, and translate the result back.
   - The translation table is an explicit, versioned, reviewable file.
   - A round-trip test (convert, then convert back) must reproduce the original model exactly.

   *v1 did the opposite.* It patched biomeneco to accept yeast-GEM IDs. Its KEGG-based parts
   then silently did nothing, and they were replaced by hand-written code.
2. **Don't reimplement what the tool computes.** Seeds, targets, cofactor seeds and the choice
   of solution are biomeneco's job.
   - The only inputs we choose are its documented parameters: `objective_function_id`, `sinks`,
     `compartments` and `max_solutions`.
   - Each one is recorded in the config with the reason for its value.

   *v1 hand-built the seeds, cofactor list and targets, and added its own MILP on top.* Each of
   those is a place where our choices, not the tool, shaped the result.
3. **Patch the tool only for bugs**, meaning ones that stop it from running or make its output
   wrong.
   - One minimal commit per fix, written so it could go upstream.
   - Never change its algorithm.
4. **Validate against an independent reference, and treat a perfect match as a red flag**
   (circularity), not as success. *v1 presented a gapfilled model that matched the template to
   7 significant figures as a success. It was circular by construction.*
5. **Test a claim before stating it.**
   - *v1 claimed `"M_m_0117".lstrip("M_")` returns `"0117"` and patched biomeneco on that
     basis. It returns `"m_0117"`.*
   - *v1 also reported a 3-reaction MILP fix that gave zero growth when rebuilt.*
6. **Every run must be reproducible.** Raw data stays read-only, there is one config file, and
   every run is reproducible. *biomeneco used to pick its final solution from a Python `set`,
   which made the saved model arbitrary between identical runs. Fixed.*
7. **Keep a small surface.** Few files. Delete code that is no longer used instead of leaving
   it around.

---

## What biomeneco expects (from its own worked examples)

Source: `biomeneco/tests/data.zip`, with *C. vulgaris* (10 compartments) and *L. lactis* (2).

| Element | Convention |
|---|---|
| Metabolites | `C#####__<comp>` (KEGG compound + compartment). This is ~100% of metabolites in both examples. Non-KEGG IDs are tolerated, e.g. `LTA_LLA__cytop` |
| Compartment IDs | `C_<name>`, with names `extr`, `cytop`, `mito`, `pero`, `er`, `golg`, `nuc`, `vac`, … `cytop` is the hard-coded transport hub; `extr` is the extracellular compartment |
| Reactions | `R#####__<comp>`, transports `TO…`, exchanges `EX_…` |
| Biomass | `e_Biomass__cytop`, made of `e_Protein__cytop`, `e_DNA__cytop`, `e_RNA__cytop`, `e_Lipid__cytop`, `e_Carbohydrate__cytop`, `e_Cofactor__cytop` |
| Parameters | `objective_function_id`, `sinks` (*C. vulgaris*: ATP in several compartments; *L. lactis*: none), `compartments`, `max_solutions` |
| Its own logic | KEGG universal model, `cofactors.json`, BioISO for targets, `create_trnas_reactions` for tRNAs |

## How translatable the draft is (measured 2026-12-11)

| | |
|---|---|
| Metabolites with a KEGG ID in the model's own annotations | 1325 / 2039 (65%): 1174 with one KEGG ID, 151 with several. *(Corrected 2026-12-14: an earlier version said "all have a single KEGG ID". The model stores several IDs as one `;`-joined string, and the first count didn't split them.)* |
| Collisions (two model metabolites, same KEGG ID, same compartment) | 4, e.g. α/β-fructose-6-phosphate |
| Metabolites without a KEGG annotation | 714. MetaNetX IDs are on 1601 of 2039 metabolites (79%). *(Corrected 2026-12-14: an earlier version said every metabolite has one.)* |
| Mapped KEGG compounds present in biomeneco's universal model | 585 / 681 (86%) |
| Biomass building blocks | 41 / 60 KEGG and in the universal model, 7 KEGG but not in it, **12 with no KEGG equivalent** |

The 12 with no KEGG equivalent are the lipid backbone/chain pseudo-metabolites of yeast-GEM's
lipid scheme, plus the carbohydrate pool. KEGG cannot represent them, so if they are blocked,
biomeneco will report them as not reconstructable. Fixing them is then a curation step, not
gapfilling. This should be known before running.

---

## Pipeline v2 (route A, decided 2026-12-11)

**Decisions**

| Topic | Decision |
|---|---|
| Universal model | the curated *R. toruloides* GEM, **not** biomeneco's KEGG universal: 95% of its 11,388 reactions are not in the yeast model, and KEGG mixes bacteria, plants and animals |
| IDs | **route A**: biomeneco runs on the draft's own `s_`/`r_` IDs. There is no translation layer, because draft and universal share IDs |
| biomeneco | its few KEGG/merlin-dependent parts are changed **inside biomeneco**, made general and upstreamable. The gapfilling algorithm is not touched |
| Medium (seeds) | `data/raw/seeds.txt` minus the non-glucose carbon sources: glucose, all minerals and the 5 vitamins. v1 had silently dropped the vitamins and 9 ions |
| `sinks` | `data/raw/artefacts.txt`: your list of cofactors assumed available |
| MetaNetX | only to translate the 66 MetaCyc entries of `seeds.txt` + `artefacts.txt` into model IDs |
| Compartments | not a parameter any more. biomeneco's `compartments` copies a compartment-less universal into each compartment, but the *R. toruloides* universal already has curated compartments, so reactions keep theirs |
| Objective | `objective_function_id = r_4041` (biomass reaction). This mirrors biomeneco's `e_Biomass` → `e_Protein`… structure; `r_2111` only reaches one level |
| NGAM | the draft is infeasible at NGAM ≥ 3.39 (it can't make ATP), so it is relaxed to 0 during curation and gapfilling and restored for validation |

**biomeneco changes.** Each change was tested on the draft, and each is one commit.

1. **Biomass pool vs plain metabolite.** `get_pre_precursors` decides this with a KEGG check
   (`^C\d{5}__`). On other IDs it treats ATP, H2O, sulphate and riboflavin as "pools" of an
   *arbitrary* reaction and invents targets. Measured: ATP became a "pool" of pyruvate
   carboxylase. Fix: decide by reaction count, which is what the check stands for. KEGG
   models behave as before.
2. **tRNA sinks.** `create_trnas_reactions` excludes the protein pool from the tRNA sinks by
   the hard-coded *name* `"e-Protein"`. On the draft it created `Sk_s_3717`, a free supply of
   protein. Fix: exclude the pool by identity, i.e. the metabolite the protein reaction
   produces for biomass.
3. **Cofactor seeds.** `identify_additional_seeds` reads compartments from an `__` ID suffix,
   and matches cofactors only by KEGG ID. Fix: use the metabolite's `compartment` attribute,
   and accept a cofactor list in model IDs. biomeneco's own `cofactors.json` is translated
   through the model's KEGG annotations.
4. **Universal model.** `GapFiller.from_folder` always copies biomeneco's bundled KEGG
   universal, clones it into compartments and adds artificial transports to a hard-coded
   `cytop` hub. Fix: parameters to give a universal model path, and to skip cloning and
   artificial transports when the universal already has curated compartments and transports.
5. Already done: the bug fixes for crashes, `UTILITIES_PATH`, `from_sbml` without objective,
   `report()` types, the spurious `_universal` renames, and the non-deterministic solution pick.

**Steps**
- [ ] 0. Clean up the v1 code (list under *Clean-up*).
- [ ] 1. biomeneco changes 1–4, each with a test: on the draft, and on biomeneco's own
      *L. lactis* example to show KEGG models are unaffected.
- [ ] 2. Translate `seeds.txt` and `artefacts.txt` (MetaCyc) into model IDs with MetaNetX.
      Entries that match nothing in the model (generic MetaCyc classes such as `Acceptor`) are
      listed, not invented. Check which seed compounds have an exchange reaction in the draft.
- [ ] 3. **Curate:** run biomeneco's BioISO diagnosis on the draft and report what *it*
      finds blocked.
- [ ] 4. **Gapfill (biomass):** follow `MenecoRunner`'s steps: `create_trnas_reactions` →
      `sinks` → `identify_seeds` → `identify_targets` → `from_folder` (R. toruloides
      universal) → `run`.
- [ ] 5. **Validate:** growth with NGAM restored, then `notebooks/compare_with_template.ipynb`.
      Because the universal is the template, a perfect match would again mean circularity;
      expect and inspect the differences.
- [ ] 6. Phase B: astaxanthin.

### Kept from v1
- `environment.yml`, `data/raw` and its checksums, `config/config.yaml`, the astaxanthin
  module (for Phase B), the notebook, and the biomeneco bug fixes.

### Clean-up (v1 code that v2 does not use)
- Scripts: `scripts/02`–`05`.
- Modules: `src/gapfill/seeds_targets.py`, `stoichiometric.py`, and the template-universal part
  of `universal.py`.
- Config: `config/cofactor_seeds.tsv`, `config/targets_mapped.tsv`, and `config/medium.tsv`
  (replaced by `seeds.txt`).
- Their tests, and `results/` from the v1 runs.

---

## Corrections (2026-12-14)
- The draft's genes are **not** *R. toruloides* `RHTO_` IDs: 567 of 573 are `g…` IDs (presumably Phaffia's own); only 6 `RHTO_` remain.

## History

- **v1 (2026-12-11, abandoned).**
  - Universal model = *R. toruloides* GEM minus the draft, in yeast-GEM IDs.
  - biomeneco was patched to accept those IDs; its KEGG-based parts then did nothing.
  - Seeds, cofactor seeds and targets were hand-built, and a MILP was added on top.
  - It reached growth 0.070 /h, but through choices made outside biomeneco.
  - Its "reference-guided" variant was circular.
  - Full trail: `git log`, and `biomeneco` branch `feat/namespace-agnostic`.
- The compartment problem in the earlier m2m/MetaCyc run (everything placed in `[c]`) is the
  reason compartments are an explicit decision above.
