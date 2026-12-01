# -*- coding: utf-8 -*-
"""Detectability ceiling for phage-host interaction assays.

Adapted from the closed-form POD bound in ``dbound``:
    d' = (effect / sigma) * sqrt(N)
    POD <= Phi(d' - z_{1-alpha})

Here the effect is the log10 EOP margin above the assay limit of detection, sigma
is the log10 assay noise, and N is the number of independent looks (replicates or
orthogonal assays). The result is a ceiling: no detector can exceed it.
"""

from __future__ import annotations

import math

from scipy.stats import norm


def deflection(effect: float, sigma: float, n_looks: int) -> float:
    """Matched-filter deflection d' for a given effect, noise and number of looks."""
    if sigma <= 0 or n_looks <= 0:
        raise ValueError("sigma and n_looks must be positive")
    return effect / sigma * math.sqrt(n_looks)


def pod_ceiling(effect: float, sigma: float, n_looks: int, alpha: float = 0.05) -> float:
    """Upper bound on the probability of detecting the effect."""
    d = deflection(effect, sigma, n_looks)
    return float(norm.cdf(d - norm.ppf(1 - alpha)))


def replicates_for_pod(effect: float, sigma: float, target: float = 0.8,
                       alpha: float = 0.05) -> int:
    """Independent looks needed for the ceiling to reach ``target``."""
    if effect <= 0:
        return 10 ** 6
    z = norm.ppf(target) + norm.ppf(1 - alpha)
    return int(math.ceil((z * sigma / effect) ** 2))


def eop_detectability(eop: float, lod: float = 1e-3, sigma: float = 0.5,
                      n_looks: int = 3, alpha: float = 0.05) -> dict:
    """Detectability of a given EOP against an assay limit of detection."""
    if eop <= 0 or lod <= 0:
        raise ValueError("eop and lod must be positive")
    effect = math.log10(eop) - math.log10(lod)
    return {
        "eop": eop,
        "lod": lod,
        "effect_log10": round(effect, 3),
        "sigma": sigma,
        "n_looks": n_looks,
        "pod_ceiling": round(pod_ceiling(effect, sigma, n_looks, alpha), 3),
        "replicates_for_0.8": replicates_for_pod(effect, sigma, 0.8, alpha),
        "note": "ceiling, not a prediction; assumes log10-normal assay noise",
    }


def eop_sweep(eops, lod: float = 1e-3, sigma: float = 0.5,
              n_looks: int = 1, alpha: float = 0.05) -> list:
    """Design table: POD ceiling and required replicates across EOP values."""
    return [eop_detectability(e, lod, sigma, n_looks, alpha) for e in eops]


def min_detectable_effect(sigma: float, n_looks: int, power: float = 0.8,
                          alpha: float = 0.05) -> float:
    """Smallest log10 effect detectable with the stated power (the floor)."""
    if sigma <= 0 or n_looks <= 0:
        raise ValueError("sigma and n_looks must be positive")
    z = norm.ppf(power) + norm.ppf(1 - alpha)
    return z * sigma / math.sqrt(n_looks)


def min_detectable_eop(lod: float, sigma: float, n_looks: int, power: float = 0.8,
                       alpha: float = 0.05) -> float:
    """Smallest EOP that the assay can detect with the stated power."""
    if lod <= 0:
        raise ValueError("lod must be positive")
    return lod * 10 ** min_detectable_effect(sigma, n_looks, power, alpha)


def floor_sweep(ns, lod: float = 1e-3, sigma: float = 0.5,
                power: float = 0.8, alpha: float = 0.05) -> list:
    """Design table: minimum detectable EOP as a function of replicates."""
    rows = []
    for n in ns:
        effect = min_detectable_effect(sigma, n, power, alpha)
        rows.append({
            "n_looks": n,
            "min_effect_log10": round(effect, 3),
            "min_eop": round(lod * 10 ** effect, 5),
            "power": power,
            "sigma": sigma,
            "lod": lod,
        })
    return rows
