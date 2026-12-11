"""Model loading, medium handling and production-capacity probes.

All functions are side-effect free on the caller's model unless the name says
otherwise: probes run inside `with model:` so bounds are restored.
"""
from __future__ import annotations

import csv
import hashlib
import logging
from pathlib import Path

import cobra

logger = logging.getLogger(__name__)

NO_GROWTH = 1e-9  # below this we call it "no growth"


def sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_model(path: str | Path, solver: str = "gurobi") -> cobra.Model:
    model = cobra.io.read_sbml_model(str(path))
    try:
        model.solver = solver
    except Exception as exc:  # pragma: no cover - solver availability is environmental
        logger.warning("could not set solver %s (%s); keeping %s", solver, exc, model.solver)
    return model


def read_medium(path: str | Path) -> dict[str, float]:
    """Read `config/medium.tsv` → {exchange_id: lower_bound}."""
    medium: dict[str, float] = {}
    with open(path) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            medium[row[0].strip()] = float(row[3])
    return medium


def apply_medium(model: cobra.Model, medium: dict[str, float]) -> None:
    """Close every exchange, then open only those in `medium`. Modifies `model`."""
    missing = [rid for rid in medium if rid not in model.reactions]
    if missing:
        raise KeyError(f"medium exchanges absent from model: {missing}")
    for rxn in model.exchanges:
        rxn.lower_bound = 0.0
    for rid, lower_bound in medium.items():
        model.reactions.get_by_id(rid).lower_bound = lower_bound


def max_production(model: cobra.Model, metabolite_id: str) -> float:
    """Maximum flux towards a sink on `metabolite_id`, with the medium as set.

    Returns 0.0 when the problem is infeasible, so callers can compare numbers
    without special-casing None/NaN.
    """
    if metabolite_id not in model.metabolites:
        return float("nan")
    with model:
        probe = cobra.Reaction("__probe_sink__", lower_bound=0.0, upper_bound=1000.0)
        model.add_reactions([probe])
        probe.add_metabolites({model.metabolites.get_by_id(metabolite_id): -1.0})
        model.objective = probe
        value = model.slim_optimize()
    if value is None or value != value:  # NaN == infeasible
        return 0.0
    return float(value)


def growth(model: cobra.Model, objective_id: str | None = None) -> float:
    """Growth rate with the current bounds; 0.0 if infeasible."""
    with model:
        if objective_id is not None:
            model.objective = objective_id
        value = model.slim_optimize()
    if value is None or value != value:
        return 0.0
    return float(value)


def relax_ngam(model: cobra.Model, ngam_id: str) -> float:
    """Set the non-growth maintenance lower bound to 0. Returns the old bound.

    Gapfilling tools (meneco) ignore bounds, but FBA does not: an NGAM floor on
    a model that cannot make ATP is infeasible rather than zero-growth, which
    hides the real gaps.
    """
    rxn = model.reactions.get_by_id(ngam_id)
    previous = rxn.lower_bound
    rxn.lower_bound = 0.0
    return previous
