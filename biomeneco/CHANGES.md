# Changes to biomeneco

This folder is a copy of [biomeneco](https://github.com/BioSystemsUM/biomeneco) (MIT licence),
taken from branch `gap_filler_model` at commit `1fa80ff`, with the changes below applied so the
workflow in this repository runs against the version it needs. The upstream repository itself is
untouched.

Left out of the copy, because the workflow does not use them: `utilities/universal_model.xml`
(the 21 MB KEGG universal model: this workflow uses the curated *R. toruloides* model instead),
`tests/data.zip` and `tests/data/` (119 MB of test data; biomeneco's own tests that need them will
not run here).

Compared with `gap_filler_model` at `1fa80ff`. Defaults keep the original behaviour, so models in
biomeneco's usual KEGG/merlin format (`C00002__cytop`, `e-Protein`) run as before.

## Bug fixes

- The package can be imported again: a leftover import of the deleted `write_sbml` module and a
  bare `@deprecated` both crashed at import time.
- `utils.py`: missing imports (`Metabolite`, `write_sbml_model`, `os`) in
  `write_metabolites_to_sbml`.
- `UTILITIES_PATH` is no longer hard-coded per computer. It is read from `$BIOMENECO_UTILITIES`,
  or else from the `utilities/` folder in the repository.
- `Model.from_sbml` works without an objective, as its documentation says.
- `report()` crashed on a set that mixed metabolite objects and ids.
- `identify_additional_seeds` wrote the same seed twice and crashed.
- `add_reactions_to_model`:
  - added reactions were wrongly renamed `<id>_universal`;
  - the saved solution was picked in random order, so identical runs could save different
    models.
- `from_folder` file checks could never fail; they now check the files exist.

## Support for models with other ids (e.g. yeast-GEM)

- **Biomass pools vs plain metabolites** (`Model.get_pre_precursors`): decided by the number of
  reactions, not by a KEGG id check. With other ids, ATP and water were taken for pools and gave
  wrong targets.
- **tRNA sinks** (`Model.create_trnas_reactions`): the protein pool is excluded by identity, not
  only by the name `e-Protein`. Otherwise a model whose pool has another name got a free supply
  of protein.
- **Cofactor seeds** (`GapFiller.identify_additional_seeds`): the cofactor list may use the
  model's own ids. The compartment is read from the model when the id has no `__` suffix.
- **New optional parameters of `GapFiller.from_folder`:**
  - `universal_model_path`: use another universal model instead of the bundled KEGG one;
  - `compartmentalised_universal`: the universal model already has compartments, so it is used
    as it is (no cloning, no artificial transports);
  - `protein_id`: name of the protein pool, passed to `create_trnas_reactions`;
  - `cofactors_path`: cofactor list for `identify_additional_seeds`.

## Environment note

meneco needs clingo 5.6.2: clingo 5.8 changes its output format and breaks clyngor.
