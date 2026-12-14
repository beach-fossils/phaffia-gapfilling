# Report: gapfilling the Phaffia draft model with biomeneco

Everything that was done, in order, with the numbers behind it. For how to run the workflow see
`README.md`.

## 1. Starting point

| | |
|---|---|
| Draft (`phaffia_draft.sbml`) | 2177 reactions, 14 compartments. Built from the *R. toruloides* model by orthology. Every draft reaction and metabolite is also in that model |
| Reference (`rhto_gem_v1.3.0.sbml`) | curated *R. toruloides* model, 2723 reactions. Grows on the medium at 0.075 h⁻¹ |
| Previous attempt | m2m / meneco with MetaCyc: 62 reactions added, all placed in the cytosol |
| Draft on the medium | **infeasible**: it cannot make ATP, so it cannot even pay its maintenance cost |

## 2. Approach

- **biomeneco is the core.** It runs as designed (the steps of its own `MenecoRunner`), on the
  draft's own ids.
- **The universal model (where candidate reactions come from) is the curated *R. toruloides*
  model.** It uses the same ids as the draft, so no id translation is needed, and its reactions
  keep their curated compartments. KEGG's universal model was rejected because 95% of its
  11,388 reactions are not in this yeast model.
- **Inputs come from your files.**
  - Medium = `seeds.txt` with glucose as the only carbon source. All minerals are kept, and the
    5 vitamins are given at trace uptake.
  - Cofactors assumed available = `artefacts.txt`, in every compartment.
  - MetaNetX 4.5 translates their MetaCyc ids. Six cases MetaNetX cannot decide are settled in
    `config/manual_mapping.tsv`, each with a reason.

## 3. What was done

1. **Project set up**: read-only raw data with checksums, git, a pinned conda environment, one
   config file, and one command (`run_workflow.py`).
2. **Inputs prepared** (step `prepare`).
   - 15 medium uptakes opened.
   - 82 cofactor sinks.
   - 29 entries of your files not used, each with its reason in `data/processed/unmatched.tsv`:
     the other carbon sources, ions the draft cannot take up, and MetaCyc classes with no
     counterpart in a yeast model.
   - The compartment was added to metabolite names, e.g. "ATP [cytoplasm]".
3. **Draft explored** (`notebooks/1_explore_draft.ipynb`).
   - 38 of 60 biomass parts are blocked.
   - 97% of its reactions are blocked (template: 33%).
   - **11 reactions the template cannot grow without are missing from the draft.**
   - Its genes are mostly Phaffia `g…` ids (567).
4. **biomeneco made to run on this model.** Changes in `biomeneco/`, branch
   `feat/namespace-agnostic`, each a separate commit:
   - **bug fixes:**
     - import errors;
     - hard-coded paths;
     - a crash in its report;
     - a crash when writing seeds;
     - added reactions were wrongly renamed `…_universal`;
     - the saved solution was chosen in random order.
   - **conventions** (defaults keep the old behaviour):
     - plain metabolites (ATP, water) are no longer mistaken for biomass pools when ids are not
       KEGG-style;
     - the protein pool is excluded from the tRNA sinks by identity, not by its name;
     - the cofactor list can use the model's own ids;
     - a curated universal model with compartments can be used as it is.
5. **biomeneco run** (step `gapfill`).
   - It found 14 targets and added **10 reactions**, its single minimal solution.
   - **The model did not grow yet.** biomeneco checks whether metabolites can be *reached*, not
     whether mass and energy balance. The free cofactor supplies (ATP, CoA, glutathione…) also
     hide gaps from its target search.
6. **Tried and dropped** (none restored growth):
   - adding all 14 missing central-carbon reactions;
   - adding the 121 reactions that would fix the draft's extra dead ends;
   - a deeper biomeneco target search (level 3), which did not reach ergosterol and made the
     targets less consistent.
7. **FBA gapfilling step** (step `fba`, cobra's `GapFiller`).
   - It finds the smallest set of extra *R. toruloides* reactions with which the model grows at
     least half as fast as the template. Maintenance is on and there are no free supplies.
   - It found **12 reactions**, in 3 alternative solutions. Each one was verified by rebuilding
     the model.
8. **Validated** (`notebooks/2_validate.ipynb`).

## 4. Result

**Growth 0.042 h⁻¹** (template 0.075 h⁻¹), with maintenance on and no free supplies. It passes
both sanity checks: no ATP from nothing, and no growth without a carbon source.

| reaction | name | added by |
|---|---|---|
| `r_0015` | 2,5-diamino-6-ribosylamino-4(3H)-pyrimidinone 5'-phosphate reductase | biomeneco |
| `r_0038` | 3,4-dihydroxy-2-butanone-4-phosphate synthase | biomeneco |
| `r_0564` | imidazoleglycerol-phosphate dehydratase | biomeneco |
| `r_0678` | L-aminoadipate-semialdehyde dehydrogenase (NADPH) | biomeneco |
| `r_0909` | phosphoribosyl-AMP cyclohydrolase | biomeneco |
| `r_0910` | phosphoribosyl-ATP pyrophosphatase | biomeneco |
| `r_0938` | prephenate dehydratase | biomeneco |
| `r_0957` | pyrroline-5-carboxylate reductase | biomeneco |
| `r_1083` | uroporphyrinogen-III synthase | biomeneco |
| `r_1667` | bicarbonate formation | biomeneco |
| `r_0243` | C-8 sterol isomerase | FBA step |
| `r_0312` | cysteine synthase | FBA step |
| `r_0327` | dCTP deaminase | FBA step |
| `r_0438` | ferrocytochrome-c:oxygen oxidoreductase (cytochrome c oxidase) | FBA step |
| `r_0883` | phosphoadenylyl-sulfate reductase (thioredoxin) | FBA step |
| `r_2540` | phosphatidylglycerolphosphate synthase (1-16:0, 2-18:1), mitochondrial membrane | FBA step |
| `r_2546` | PGP phosphatase (1-16:0, 2-18:1), mitochondrial membrane | FBA step |
| `r_2576` | CL synthase (1-16:0, 2-18:1, 3-16:0, 4-18:1), mitochondrial membrane | FBA step |
| `r_2704` | MLCL acyltransferase, mitochondrial membrane | FBA step |
| `t_0173` | DAG lipase (1-18:0, 2-18:2), lipid particle | FBA step |
| `t_0276` | MLCL acyltransferase, mitochondrial membrane | FBA step |
| `t_0525` | PI synthase (1-18:0, 2-18:1), endoplasmic reticulum membrane | FBA step |

- **The same in all 3 FBA solutions:** cytochrome c oxidase (energy), C-8 sterol isomerase
  (ergosterol), PAPS reductase (sulphate → cysteine/methionine).
- **Interchangeable in the FBA solutions:**
  - the dTMP route (`r_0326` / `r_0327` / `r_0973`);
  - the sulphur route (`r_0312` / `r_0813`);
  - the fatty-acid variant of each lipid reaction. The model has one reaction per fatty-acid
    combination, so which variant gets picked is arbitrary.
- 9 of the 11 essential reactions missing from the draft were added by biomeneco; the FBA step
  added the other 2.
- **All 22 are "genome evidence: pending".**

**Validation, for discussion:**
- Glucose enters glycolysis, but phosphofructokinase, enolase and pyruvate kinase carry no flux.
  Phosphoglycerate mutase is missing, and energy comes from respiration instead: cytochrome c
  oxidase runs at 1.5× the template's flux.
- It grows on 11 carbon sources; the template grows on 52.
- It is not a copy of the template: 21 of the 455 reactions the template uses are absent.

## 5. Corrections made during the work

Some statements made during the work were wrong and were corrected after testing:

- An early variant selected candidates by "reactions the template uses". It reproduced the
  template exactly, **because it was circular**. It was retracted.
- A solver answer was claimed to restore growth with 3 reactions, but gave 0 growth when the
  model was rebuilt. Since then every answer is verified.
- The draft's genes were first described as *R. toruloides* ids; 567 of 573 are Phaffia `g…`
  ids.
- MetaNetX ids cover 79% of draft metabolites, not all of them.
- Phosphoglycerate mutase was at first named as *the* cause of the lipid block. Testing showed it
  is needed for ATP but is not the whole cause.

## 6. Open points

- **Genome evidence** for the 22 added reactions. This needs the Phaffia protein sequences behind
  the draft's `g…` ids.
- **Phosphoglycerate mutase** is still missing (lower glycolysis carries no flux).
- **Astaxanthin**: the pathway module is ready (`config/astaxanthin_*`), not yet added.
- biomeneco on its own *C. vulgaris* example did not finish within 2 h, so it has not been
  compared with its published output.
- The draft's organism tag still says *R. toruloides* (NCBI taxon 1130832).

## 7. Reproduce

```
conda env create -f environment.yml
conda run -n biomeneco_samantha pip install -e biomeneco     # branch feat/namespace-agnostic, commit 1e0c2b3
conda run -n biomeneco_samantha python run_workflow.py
```

The final model is `results/biomass/final_model_fba.xml`.
