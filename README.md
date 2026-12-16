# Gapfilling the Phaffia draft model with biomeneco

Goal: make the *Phaffia rhodozyma* draft model grow on a minimal glucose
medium using biomeneco. Astaxanthin production comes next.

**What was done and what came out of it: [`REPORT.md`](REPORT.md).** This file is how to run it.

![workflow](docs/workflow.svg)

## What goes in

Four input files and one settings file. Nothing else needs touching, and the workflow never
writes to them.

| | |
|---|---|
| `data/raw/phaffia_draft.sbml` | the model being gapfilled |
| `data/raw/rhto_gem_v1.3.0.sbml` | the curated *R. toruloides* model: candidate reactions, and the reference |
| `data/raw/seeds.txt` | the medium (MetaCyc ids) |
| `data/raw/artefacts.txt` | cofactors assumed available (MetaCyc ids) |
| `config/config.yaml` | every setting: which carbon source, uptake rates, the biomass reaction, the solver |

To change the medium, edit `seeds.txt` or the `medium:` block in `config/config.yaml`, then run
again. Everything downstream is regenerated.

Not used: `data/raw/previous_attempt/` holds files from the earlier m2m attempt, kept only as a
record.

## What comes out

| | |
|---|---|
| `data/processed/` | the translated inputs: which uptakes are opened (`medium.csv`), which cofactors are supplied (`sinks.csv`), and what could not be translated and why (`unmatched.csv`) |
| `results/biomass/biomeneco_inputs/` | the four files biomeneco reads, including the seeds and targets it worked out itself |
| `results/biomass/` | **`final_model_fba.xml` is the final model**, plus `added_reactions.csv`, `fba_gapfill.csv` and `manifest.json` |
| `notebooks/` | the draft before gapfilling, and the result compared with the reference |

## Run

```
conda env create -f environment.yml
conda run -n biomeneco_samantha pip install -e biomeneco
conda run -n biomeneco_samantha python run_workflow.py       # or: ... run_workflow.py gapfill fba
```

Needs a Gurobi licence. MetaNetX 4.5 is downloaded automatically and checked against
`config/metanetx_4.5.sha256`. `biomeneco/` is a copy of
[biomeneco](https://github.com/BioSystemsUM/biomeneco) with the fixes this workflow needs, so no
separate install is required; see [`biomeneco/CHANGES.md`](biomeneco/CHANGES.md).

## Steps

| step | what it does | output |
|---|---|---|
| `prepare` | medium from `seeds.txt` (glucose as only carbon source), sinks from `artefacts.txt` (MetaCyc → model ids via MetaNetX), compartment added to metabolite names | `data/processed/` |
| `gapfill` | biomeneco, following its own `MenecoRunner` steps | `results/biomass/biomeneco_inputs/`, `biomeneco_outputs/` |
| `finalise` | maintenance restored, added reactions listed | `results/biomass/final_model.xml`, `added_reactions.csv` |
| `fba` | smallest set of extra template reactions with which the model grows (cobra `GapFiller`, each answer verified) | `results/biomass/final_model_fba.xml`, `fba_gapfill.csv` |

## Notebooks

Written by hand, not produced by the workflow. They read what the workflow wrote, and running one
fills in its outputs again:

```
python scripts/run_notebook.py notebooks/1_explore_draft.ipynb   # the draft before gapfilling
python scripts/run_notebook.py notebooks/2_validate.ipynb        # the result vs the reference
```

Tests: `conda run -n biomeneco_samantha python -m pytest tests`
