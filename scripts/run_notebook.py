#!/usr/bin/env python
"""Execute a workflow notebook in place.

Gurobi prints its licence banner (licence id, registered e-mail) into cell outputs; those
lines are removed before the notebook is saved.

Usage: python scripts/run_notebook.py notebooks/1_explore_draft.ipynb
"""
from __future__ import annotations

import sys
from pathlib import Path

import nbformat
from nbclient import NotebookClient

LICENCE_MARKERS = ("WLSAccessID", "WLSSecret", "LicenseID", "Academic license", "license - for")


def strip_licence_output(nb) -> int:
    removed = 0
    for cell in nb.cells:
        if cell.cell_type != "code":
            continue
        kept = []
        for output in cell.get("outputs", []):
            text = output.get("text", "")
            if output.get("output_type") == "stream" and any(m in text for m in LICENCE_MARKERS):
                lines = [ln for ln in text.splitlines(keepends=True)
                         if not any(m in ln for m in LICENCE_MARKERS)]
                removed += 1
                if not "".join(lines).strip():
                    continue
                output["text"] = "".join(lines)
            kept.append(output)
        cell["outputs"] = kept
    return removed


def main() -> int:
    path = Path(sys.argv[1]).resolve()
    nb = nbformat.read(path, as_version=4)
    NotebookClient(nb, timeout=3600, kernel_name=nb.metadata.get("kernelspec", {}).get("name", "python3"),
                   resources={"metadata": {"path": str(path.parent)}}).execute()
    removed = strip_licence_output(nb)
    nbformat.write(nb, path)
    print(f"executed {path.name}; licence lines removed from {removed} outputs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
