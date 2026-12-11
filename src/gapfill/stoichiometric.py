"""Minimal stoichiometric completion: the step meneco cannot do.

meneco requires every reactant of a reaction to be producible before that
reaction can fire. ATP is a reactant of the reactions that make ATP, so ATP can
never bootstrap itself and has to be supplied as a seed - measured, not assumed:
on the curated template, which grows, every candidate carrier including ATP comes
back topologically unproducible. Once ATP is an assumption, an energetic gap such
as a missing phosphoglycerate mutase is invisible to meneco.

This module asks a MILP for the smallest set of candidate reactions that makes
the model grow, which does account for stoichiometry.

Numerical note, learned the hard way: a naive big-M formulation is unsafe here.
With M = 1000 and Gurobi's default integrality tolerance, a binary at y = 1e-8
still licenses 1e-5 of flux, and a trace flux is enough to break a
conserved-moiety deadlock and fake growth. The first solution obtained that way
claimed 3 reactions sufficed, but rebuilding the model with only those 3 gave
zero growth. Hence: a tight integrality tolerance, per-reaction big-M, and -
most importantly - every solution is verified by rebuilding the model from
scratch, with the loop refusing to return an unverified answer.
"""
from __future__ import annotations

import logging

import cobra
import optlang

logger = logging.getLogger(__name__)

GROWTH_TOLERANCE = 1e-6


def _tighten_integrality(model: cobra.Model) -> None:
    """Make the solver's notion of "binary is zero" strict enough to trust."""
    try:
        model.solver.configuration.tolerances.integrality = 1e-9
    except Exception:  # pragma: no cover - not all solvers expose this
        logger.debug("could not set integrality tolerance", exc_info=True)
    problem = getattr(model.solver, "problem", None)
    if problem is not None and hasattr(problem, "setParam"):  # gurobi
        for name, value in (("IntFeasTol", 1e-9), ("MIPGap", 0.0), ("MIPGapAbs", 0.0)):
            try:
                problem.setParam(name, value)
            except Exception:
                logger.debug("could not set gurobi %s", name, exc_info=True)


def verify(
    base: cobra.Model, donor: cobra.Model, reaction_ids: list[str],
    objective_id: str, threshold: float,
) -> float:
    """Growth of `base` + exactly `reaction_ids`, rebuilt from scratch."""
    trial = base.copy()
    trial.add_reactions([donor.reactions.get_by_id(rid).copy() for rid in reaction_ids])
    trial.objective = objective_id
    value = trial.slim_optimize()
    return 0.0 if value is None or value != value else float(value)


def minimal_completion(
    base: cobra.Model,
    donor: cobra.Model,
    objective_id: str,
    min_growth: float = 0.01,
    max_rounds: int = 8,
) -> tuple[list[str], float]:
    """Smallest subset of `donor` reactions that lets `base` reach `min_growth`.

    Returns (reaction_ids, verified_growth). An empty list means no verified
    completion was found; the caller must not assume success.

    Each candidate reaction gets a binary y and a constraint
    forward + reverse <= M_r * y, with M_r the reaction's own bound. The
    objective minimises sum(y). After each solve the candidate set is verified in
    a freshly built model; if verification fails, that exact subset is excluded by
    a no-good cut and the MILP is re-solved, so trace-flux artefacts cannot be
    returned as answers.
    """
    candidates = [r.id for r in donor.reactions]
    if not candidates:
        return [], 0.0

    work = base.copy()
    work.add_reactions([r.copy() for r in donor.reactions])
    _tighten_integrality(work)

    biomass = work.reactions.get_by_id(objective_id)
    biomass.lower_bound = min_growth

    indicators: dict[str, optlang.interface.Variable] = {}
    for rid in candidates:
        reaction = work.reactions.get_by_id(rid)
        big_m = max(abs(reaction.upper_bound), abs(reaction.lower_bound)) or 1000.0
        y = work.problem.Variable(f"_y_{rid}", type="binary")
        indicators[rid] = y
        work.add_cons_vars([y])
        work.add_cons_vars([work.problem.Constraint(
            reaction.forward_variable + reaction.reverse_variable - big_m * y,
            ub=0, name=f"_ind_{rid}",
        )])
    work.objective = work.problem.Objective(
        optlang.symbolics.add(list(indicators.values())), direction="min"
    )

    for round_number in range(1, max_rounds + 1):
        work.optimize()
        if work.solver.status != "optimal":
            logger.warning("MILP not optimal in round %d (%s)", round_number, work.solver.status)
            return [], 0.0
        chosen = sorted(rid for rid, y in indicators.items() if y.primal > 0.5)
        growth = verify(base, donor, chosen, objective_id, min_growth)
        logger.info("round %d: %d reactions proposed, verified growth %.4g",
                    round_number, len(chosen), growth)
        if growth >= min_growth - GROWTH_TOLERANCE:
            return chosen, growth

        # No-good cut: forbid exactly this subset, keep searching.
        logger.warning("round %d proposal did not verify; excluding it and re-solving",
                       round_number)
        chosen_vars = [indicators[rid] for rid in chosen]
        others = [indicators[rid] for rid in candidates if rid not in set(chosen)]
        work.add_cons_vars([work.problem.Constraint(
            optlang.symbolics.add(chosen_vars) - optlang.symbolics.add(others)
            if others else optlang.symbolics.add(chosen_vars),
            ub=len(chosen) - 1, name=f"_nogood_{round_number}",
        )])

    logger.error("no verified completion after %d rounds", max_rounds)
    return [], 0.0
