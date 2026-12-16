#!/usr/bin/env python
"""Run the gapfilling workflow, or some of its steps, in order.

  python run_workflow.py                       # prepare, gapfill, finalise, fba
  python run_workflow.py gapfill fba           # only these steps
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
import yaml  # noqa: E402  (only to read the log path for the closing message)
LOG_FILE = ROOT / yaml.safe_load(open(ROOT / "config/config.yaml")).get("log_file", "logs/workflow.log")

STEPS = {
    "prepare": ["scripts/01_prepare_inputs.py"],                 # medium, sinks, cofactors, models
    "gapfill": ["scripts/02_run_biomeneco.py", "--run-id", RUN_ID],   # biomeneco
    "finalise": ["scripts/03_finalise.py", "--run-id", RUN_ID],       # restore NGAM, list additions
    "fba": ["scripts/04_fba_gapfill.py", "--run-id", RUN_ID],         # FBA gapfilling on top of biomeneco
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
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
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
    print("\ndone. the final model is results/biomass/final_model_fba.xml")
    print(f"log: {LOG_FILE.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
