# Gapfilling the Phaffia draft model with biomeneco

Goal: make the Phaffia (*Xanthophyllomyces dendrorhous*) draft model grow on a minimal glucose
medium using biomeneco. Astaxanthin production comes next.

## Run

```
conda env create -f environment.yml
conda run -n biomeneco_samantha pip install -e biomeneco     # biomeneco, branch feat/namespace-agnostic
conda run -n biomeneco_samantha python run_workflow.py       # or: ... run_workflow.py gapfill fba
```

Needs a Gurobi licence. MetaNetX 4.5 is downloaded automatically and checked against
`config/metanetx_4.5.sha256`.

## Inputs (`data/raw/`, read-only)

| file | what |
|---|---|
| `phaffia_draft.sbml` | the draft: the *R. toruloides* model reduced by orthology |
| `rhto_gem_v1.3.0.sbml` | curated *R. toruloides* model: reference, and biomeneco's universal model |
| `seeds.txt` | medium (MetaCyc ids) |
| `artefacts.txt` | cofactors assumed available (MetaCyc ids) |

## Steps

| step | what it does | output |
|---|---|---|
| `prepare` | medium from `seeds.txt` (glucose as only carbon source), sinks from `artefacts.txt` (MetaCyc → model ids via MetaNetX), compartment added to metabolite names | `data/processed/` |
| `explore` | the draft before gapfilling, compared with the template | `notebooks/1_explore_draft.ipynb` |
| `gapfill` | biomeneco, following its own `MenecoRunner` steps | `results/biomass/biomeneco/` |
| `finalise` | maintenance restored, added reactions listed | `results/biomass/final_model.xml`, `added_reactions.tsv` |
| `fba` | smallest set of extra template reactions with which the model grows (cobra `GapFiller`, each answer verified) | `results/biomass/final_model_fba.xml`, `fba_gapfill.tsv` |
| `validate` | the gapfilled model compared with the template | `notebooks/2_validate.ipynb` |

## Current result

- **biomeneco** adds 10 reactions (histidine, phenylalanine, proline, lysine, riboflavin, heme,
  bicarbonate). The model does not grow yet: meneco checks that metabolites can be *reached*, not
  that mass and energy balance.
- **The FBA step** adds 12 more (cytochrome c oxidase, ergosterol and sulphate assimilation in every
  solution; the rest are interchangeable). Growth: **0.042 h⁻¹** (template: 0.075 h⁻¹).

## Choices

- **Universal model = the *R. toruloides* model.** It uses the same ids as the draft, so no id
  translation is needed, and its reactions keep their curated compartments.
- **Medium**: everything in `seeds.txt` except the other carbon sources. The vitamins get a trace
  uptake (0.01) so they cannot act as a carbon source.
- **Sinks**: everything in `artefacts.txt`, in every compartment where the model has it.
- **Maintenance (NGAM)**: relaxed during gapfilling (the draft cannot make ATP), restored after.
- **biomeneco** (branch `feat/namespace-agnostic`): bug fixes, plus small changes so it works with
  ids that are not KEGG-style. The defaults keep its original behaviour. See `git log` in `biomeneco/`.

## Open points

- **Genome evidence** for the 22 added reactions. This needs the Phaffia protein sequences the
  draft's `g…` gene ids come from.
- **Glycolysis**: phosphoglycerate mutase is still missing; energy comes from respiration.
- **Astaxanthin**: the pathway module is ready in `config/astaxanthin_*`.
- biomeneco on its own *C. vulgaris* example did not finish within 2 h, so it was not compared
  with its published output.
- The draft's organism tag still says *R. toruloides*.
