# Inputs

These four files are what the workflow reads. They are never modified: everything the workflow
produces goes to `data/processed/` and `results/`. Checksums are in `SHA256SUMS`.

| file | what it is | used for |
|---|---|---|
| `phaffia_draft.sbml` | the Phaffia draft: the *R. toruloides* model reduced by orthology. 2177 reactions, 14 compartments, genes `g…` | the model being gapfilled |
| `rhto_gem_v1.3.0.sbml` | curated *R. toruloides* model, 2723 reactions | where candidate reactions come from, and the reference to compare against |
| `seeds.txt` | MetaCyc ids, one per line | the medium |
| `artefacts.txt` | MetaCyc ids, one per line | cofactors assumed available |

`seeds.txt` and `artefacts.txt` are in MetaCyc ids and tab-separated, because that is how they
came from the earlier m2m run. Step 1 translates them into model metabolites.

## `previous_attempt/`

From the earlier attempt with m2m (Metage2Metabo) and MetaCyc, before this workflow. **Nothing
here is used**, it is kept only as a record:

| file | what it is |
|---|---|
| `targets.txt` | the 38 targets chosen by hand back then. This workflow does not use it: biomeneco works out its own targets (it found 14) |
| `previous_m2m_solution.tsv` | that run's 62 added reactions, all placed in the cytosol because MetaCyc has no compartments |
| `metacyc_23.0.padmet` | the MetaCyc 23.0 database it used. Too large for the repository, so not included |
