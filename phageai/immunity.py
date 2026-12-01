# -*- coding: utf-8 -*-
"""Immune interference module for phage therapy (heuristic, literature-informed)."""

from __future__ import annotations

import math


def neutralization_fraction(titer: float, ic50: float) -> float:
    """Fraction of phage neutralised at a given anti-phage antibody titre.

    ``titer`` and ``ic50`` are in the same arbitrary units (e.g. reciprocal
    serum dilution). The curve is a simple Hill-1 saturation.
    """
    if titer <= 0:
        return 0.0
    if ic50 <= 0:
        return 1.0
    return titer / (titer + ic50)


def clearance_second_order(c0: float, k: float, t: float) -> float:
    """Concentration after time ``t`` under second-order clearance.

    dC/dt = -k C^2  ->  C(t) = C0 / (1 + C0 k t)
    """
    if c0 <= 0:
        return 0.0
    if k <= 0 or t <= 0:
        return c0
    return c0 / (1.0 + c0 * k * t)


def effective_exposure(dose: float, k: float, t: float, titer: float, ic50: float) -> float:
    """Phage exposure surviving both clearance and antibody neutralisation."""
    return clearance_second_order(dose, k, t) * (1.0 - neutralization_fraction(titer, ic50))


ROUTE_WEIGHT = {
    "intravenous": 1.0,
    "intraperitoneal": 0.8,
    "intramuscular": 0.6,
    "oral": 0.35,
    "topical": 0.2,
    "inhaled": 0.5,
}

MORPHOTYPE_WEIGHT = {
    "myovirus": 0.7,
    "siphovirus": 0.55,
    "podovirus": 0.5,
    "filamentous": 0.8,
}


def immune_interference_risk(
    route: str = "intravenous",
    prior_igg: float = 0.3,
    purified: bool = True,
    morphotype: str = "myovirus",
) -> dict:
    """Heuristic 0-1 risk that host immunity reduces phage exposure.

    This is a transparent prior, not a validated predictor. ``prior_igg`` is the
    assumed fraction of donors with pre-existing anti-phage IgG; ``purified``
    indicates low endotoxin/particulate load.
    """
    r = ROUTE_WEIGHT.get(route, 0.7)
    m = MORPHOTYPE_WEIGHT.get(morphotype, 0.6)
    p = 0.0 if purified else 0.25
    score = min(1.0, 0.45 * r + 0.30 * prior_igg + 0.15 * m + p)

    if score < 0.35:
        band = "low"
    elif score < 0.6:
        band = "moderate"
    else:
        band = "high"

    return {
        "score": round(score, 3),
        "band": band,
        "components": {
            "route": r,
            "prior_igg": prior_igg,
            "morphotype": m,
            "impurity": p,
        },
        "note": "heuristic prior; measure anti-phage IgG and serum neutralisation before use",
    }
