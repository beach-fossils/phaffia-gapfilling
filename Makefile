# Gapfilling the Phaffia draft with biomeneco.   Run everything:  make all
# Environment: conda env create -f environment.yml   (+ biomeneco: pip install -e biomeneco)
PY  := conda run -n biomeneco_samantha python
RUN ?= biomass
MNX := data/external/mnx/4.5

.PHONY: all metanetx prepare explore gapfill finalise validate test

all: prepare explore gapfill finalise validate

# MetaNetX 4.5, pinned and checksum-verified (only used to translate seeds.txt / artefacts.txt)
metanetx: $(MNX)/chem_xref.tsv $(MNX)/chem_depr.tsv
$(MNX)/%.tsv:
	mkdir -p $(MNX) && curl -s -o $@ https://www.metanetx.org/ftp/4.5/$*.tsv
	grep " $*.tsv" config/metanetx_4.5.sha256 | (cd $(MNX) && shasum -a 256 -c -)

prepare: metanetx   ## 1. medium, sinks, cofactors, models with compartment in names
	$(PY) scripts/01_prepare_inputs.py

explore:            ## draft vs template, before gapfilling
	$(PY) scripts/run_notebook.py notebooks/1_explore_draft.ipynb

gapfill:            ## 2. biomeneco (MenecoRunner steps)
	$(PY) scripts/02_run_biomeneco.py --run-id $(RUN)

finalise:           ## 3. restore maintenance, list added reactions
	$(PY) scripts/03_finalise.py --run-id $(RUN)

validate:           ## gapfilled model vs template
	$(PY) scripts/run_notebook.py notebooks/2_validate.ipynb

test:
	$(PY) -m pytest -q tests
