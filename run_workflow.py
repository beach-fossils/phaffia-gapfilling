#!/usr/bin/env python
"""Run the whole workflow, or some of its steps, in order.

  conda run -n biomeneco_samantha python run_workflow.py                  # everything
  conda run -n biomeneco_samantha python run_workflow.py gapfill finalise # only these steps

Steps: prepare, explore, gapfill, finalise, fba, validate
"""
from __future__ import annotations

import hashlib
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RUN_ID = "biomass"
MNX_DIR = ROOT / "data/external/mnx/4.5"
MNX_URL = "https://www.metanetx.org/ftp/4.5/"
MNX_CHECKSUMS = ROOT / "config/metanetx_4.5.sha256"

STEPS = {
    "prepare": ["scripts/01_prepare_inputs.py"],                          # medium, sinks, cofactors, models
    "explore": ["scripts/run_notebook.py", "notebooks/1_explore_draft.ipynb"],  # draft vs template
    "gapfill": ["scripts/02_run_biomeneco.py", "--run-id", RUN_ID],       # biomeneco
    "finalise": ["scripts/03_finalise.py", "--run-id", RUN_ID],           # restore NGAM, list additions
    "fba": ["scripts/04_fba_gapfill.py", "--run-id", RUN_ID],             # FBA gapfilling on top of biomeneco
    "validate": ["scripts/run_notebook.py", "notebooks/2_validate.ipynb"],  # gapfilled model vs template
}


def ensure_metanetx() -> None:
    """Download MetaNetX 4.5 (pinned) if missing, and verify it against the stored checksums."""
    MNX_DIR.mkdir(parents=True, exist_ok=True)
    for line in MNX_CHECKSUMS.read_text().splitlines():
        expected, name = line.split()
        path = MNX_DIR / name
        if not path.exists():
            print(f"downloading {name} ...")
            urllib.request.urlretrieve(MNX_URL + name, path)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != expected:
            sys.exit(f"checksum mismatch for {path}")


def main() -> int:
    requested = sys.argv[1:] or list(STEPS)
    unknown = [s for s in requested if s not in STEPS]
    if unknown:
        sys.exit(f"unknown step(s) {unknown}; choose from {list(STEPS)}")
    for step in STEPS:                      # always in workflow order
        if step not in requested:
            continue
        if step == "prepare":
            ensure_metanetx()
        print(f"=== {step} ===", flush=True)
        subprocess.run([sys.executable, *STEPS[step]], cwd=ROOT, check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
