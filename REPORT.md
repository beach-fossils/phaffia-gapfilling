# Report: gapfilling the Phaffia draft model with biomeneco

What I did, in order. For how to run the workflow see `README.md`.

![workflow](docs/workflow.svg)

## 1. Starting point

| | |
|---|---|
| Draft (`phaffia_draft.sbml`) | 2177 reactions, 14 compartments, built from the *R. toruloides* model by orthology |
| Reference (`rhto_gem_v1.3.0.sbml`) | curated *R. toruloides* model, 2723 reactions |
| Draft on the medium | does not grow: it cannot make ATP |

## 2. Approach

- **biomeneco is the core.** I use the copy in `biomeneco/`, where I fixed its bugs, and run it
  following its own `MenecoRunner` steps.
- **Candidate reactions come from the curated *R. toruloides* model.** The draft was built from
  this model, so both use the same ids and I did not have to translate the models themselves.
- **I only translated two input files.** `seeds.txt` (medium) and `artefacts.txt` (cofactors
  assumed available) use MetaCyc ids, so I matched their entries to model metabolites with
  MetaNetX. I settled a few unclear cases by hand in `config/manual_mapping.csv`.
  - Medium = `seeds.txt` with glucose as the only carbon source; vitamins at trace uptake.
  - Cofactors = `artefacts.txt`, in every compartment.

## 3. What I did

1. **Set up the project**: read-only raw data, git, a pinned environment, one config file, and one
   command (`run_workflow.py`).
2. **Prepared the inputs** (step `prepare`): the medium (15 uptakes) and the cofactor list (82). I
   also added the compartment to metabolite names, e.g. "ATP [cytoplasm]".
3. **Explored the draft** (`notebooks/1_explore_draft.ipynb`).
   - 38 of 60 biomass parts are blocked.
   - **11 reactions the reference cannot grow without are missing from the draft.**
4. **Fixed biomeneco.** It had bugs that stopped it from running or gave wrong results, and a few
   parts that only worked with KEGG-style ids. My copy is in `biomeneco/`, so the workflow runs
   against the version it needs; `biomeneco/CHANGES.md` lists every change. The upstream
   repository is untouched.
5. **Ran biomeneco** (step `gapfill`).
   - It added **10 reactions**, but the model did not grow yet.
   - biomeneco checks whether metabolites can be *reached*, not whether mass and energy balance,
     so some gaps stay invisible to it.
6. **Added an FBA gapfilling step** (step `fba`, cobra's `GapFiller`).
   - It finds the smallest set of extra *R. toruloides* reactions with which the model actually
     grows.
   - It added **12 reactions**, and I verified the result by rebuilding the model.
7. **Validated the result** (`notebooks/2_validate.ipynb`).

## 4. Result

**The model grows: 0.042 h⁻¹.** It also passes both sanity checks: no ATP from nothing, and no
growth without a carbon source.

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

- All 11 missing essential reactions from step 3 are included: biomeneco added 9 and the FBA
  step added the other 2.
- From the validation:
  - glucose enters glycolysis, but its lower part carries no flux, because phosphoglycerate
    mutase is missing; energy comes from respiration;
  - it is not a copy of the reference: 21 of the 455 reactions the reference uses are absent.

## 5. Open points

- Check whether the 22 added reactions make sense biologically for Phaffia.
- Phosphoglycerate mutase is missing, so the lower part of glycolysis carries no flux.
- Astaxanthin: the pathway module is ready (`config/astaxanthin_*`), but I still have to add it to
  the model and check that it produces astaxanthin.

## 6. Reproduce

```
conda env create -f environment.yml
conda run -n biomeneco_samantha pip install -e biomeneco
conda run -n biomeneco_samantha python run_workflow.py
```

The final model is `results/biomass/final_model_fba.xml`.
