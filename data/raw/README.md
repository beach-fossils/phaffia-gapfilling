# Input data

These are the raw inputs. Treat them as **read-only**: every derived file goes to `data/interim/` or `data/processed/`, never back here.
Inspected 2026-12-11.

## Models (SBML L3 + fbc v2 + groups)

### `model_Rtoruloides.sbml` (the template / reference)
- *Rhodosporidium (Rhodotorula) toruloides* GEM **rhto-GEM v1.3.0**. This is a manually curated model from the yeast-GEM family (Chalmers / SysBioChalmers).
- 2723 reactions, 2277 metabolites, 832 genes (`RHTO_xxxxx`), 96 groups (KEGG pathway names + some EC numbers).
- IDs follow the yeast-GEM namespace: reactions `r_xxxx`, metabolites `s_xxxx` / `m_xxxx`. The compartment is stored as an attribute, **not** as an ID suffix. Each (metabolite, compartment) pair has its own `s_` ID.
- 14 compartments: c, e, m, p, n, er, g, v, lp, ce, erm, mm, vm, gm.
- Objective: `r_2111` (growth). It uses yeast-GEM-style pseudoreactions: biomass `r_4041`, protein `r_4047`, carbohydrate `r_4048`, RNA `r_4049`, DNA `r_4050`, lipid backbone/chain `r_4063`/`r_4065`.
- Non-growth maintenance (NGAM) `r_4046` has a lower bound of 3.3928.
- Grows on minimal glucose medium: μ ≈ 0.074 h⁻¹.
- Annotation coverage (metabolite entries / reactions):
  - MetaNetX: **100%** / 42%
  - MetaCyc: 90% / 28%
  - KEGG: 81% / 28%
  - BiGG: 73% / 34%
  - SEED: 90% / 35%

### `output_orthofinder_from_model_Rtoruloides_cleaned_and_non_gene_reactions_needed_phaffia_genes (1).sbml` (the draft to gapfill)
- A Phaffia (*Xanthophyllomyces dendrorhous*) draft built from the template by orthology (OrthoFinder).
- 2177 reactions, 2039 metabolites, 573 genes.
- **A strict subset of the template.** Every reaction and metabolite ID exists in the template.
  - 546 template reactions were dropped because they have no Phaffia ortholog.
  - All 782 reactions without a gene rule were kept ("non_gene_reactions_needed").
- Gene IDs are still `RHTO_*`. It's still unclear whether these are *R. toruloides* IDs standing in for Phaffia orthologs.
- **FBA is infeasible** (it doesn't just predict zero growth). NGAM forces ≥ 3.39 ATP and the draft can't make ATP.

## Previous gapfilling run (m2m / meneco on MetaCyc)

### `metacyc_23.0.padmet`
- A PADMet file: the flat-text database format of the AuReMe / Metage2Metabo (m2m) toolchain (Dyliss team, Inria), made from **MetaCyc 23.0** (2019).
- Contents: 17,214 reactions, 15,678 compounds, 3,110 pathways, 26k classes, plus cross-references to KEGG (`LIGAND-CPD`/`LIGAND-RXN`), ChEBI and PubChem.
- Format: tab-separated "node / relation" lines, e.g. `RXN-15544  consumes  CDPDIACYLGLYCEROL  STOICHIOMETRY 1  COMPARTMENT c`.
- **Has almost no compartments**: 98.6% of reaction participants are `c` and 1.4% are `e`. This is where the previous run's compartment problem came from.
- It's a database, not a model. It has no flux bounds or biomass, and includes many generic classes such as `Acceptor`, `Donor-H2` and `ACYL-COA`.

### `seeds.txt`, `targets.txt`, `artefacts.txt`
- MetaCyc compound IDs plus a compartment tag (`C-BOUNDARY` for seeds, `c` for the others). These are the inputs for meneco/m2m.
  - `seeds.txt`: 32 entries (medium: sugars, O2, NH4+, Pi, SO4, ions…)
  - `targets.txt`: 38 entries (biomass precursors: NTPs, dNTPs, amino acids, lipids, ergosterol, trehalose…)
  - `artefacts.txt`: 34 entries (cofactors / currency metabolites treated as always available: ATP, NAD(P)(H), CoA, quinones, generic carriers…)
- Matching on the model's MetaCyc annotations alone leaves 14/32 seeds, 7/38 targets and 20/34 artefacts unmapped (e.g. `WATER`, `CO-A`, `SER`, `GLT`). A proper mapping (MetaNetX) is needed.

### `gapfilling_solution_with_meneco_ortho_Rtoruloides_medium.csv`
- The previous solution: 62 MetaCyc reactions to add (AuReMe "reaction to add" format).
- All 298 metabolite occurrences are in `[c]`, so the compartments are lost.
- Only 13 of the 62 map back to template reactions through annotations, and 1 of those is already in the draft.

## External resources (not in this folder yet)
- `biomeneco/utilities/universal_model.xml` (in the cloned repo): KEGG-based universal model with 11,388 reactions, 9,122 metabolites and 163 KEGG-pathway groups. It has a single compartment `in` and IDs like `R12356__in` / `C00007__in`. biomeneco clones it into every compartment it's given.
