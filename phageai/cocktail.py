# -*- coding: utf-8 -*-
"""Phage cocktail selection by greedy set cover with redundancy penalty."""

from __future__ import annotations

from itertools import combinations
from typing import Dict, List

import numpy as np


def _coverage(Y: np.ndarray, selected: List[int]) -> int:
    if not selected:
        return 0
    return int(np.any(Y[:, selected] == 1, axis=1).sum())


def greedy_cocktail(Y: np.ndarray, k: int = 3, redundancy_penalty: float = 0.15) -> Dict:
    """Select up to ``k`` phages maximising host coverage.

    ``Y`` is a host x phage 0/1 matrix. The objective is marginal coverage minus
    ``redundancy_penalty`` times already-covered hosts.
    """
    Y = np.asarray(Y)
    hosts, phages = Y.shape
    selected: List[int] = []
    covered = set()
    for _ in range(min(k, phages)):
        best_j, best_score = None, -1e9
        for j in range(phages):
            if j in selected:
                continue
            hosts_j = set(np.where(Y[:, j] == 1)[0].tolist())
            gain = len(hosts_j - covered)
            overlap = len(hosts_j & covered)
            score = gain - redundancy_penalty * overlap
            if score > best_score:
                best_score, best_j = score, j
        if best_j is None:
            break
        selected.append(best_j)
        covered |= set(np.where(Y[:, best_j] == 1)[0].tolist())
    return {
        "selected": selected,
        "coverage": round(len(covered) / hosts, 4),
        "covered_hosts": len(covered),
        "n_hosts": hosts,
    }


def brute_force_cocktail(Y: np.ndarray, k: int = 3, max_phages: int = 22) -> Dict:
    """Exact best combination for small panels; falls back to greedy."""
    Y = np.asarray(Y)
    hosts, phages = Y.shape
    if phages > max_phages:
        return greedy_cocktail(Y, k=k)
    best, best_cov = None, -1
    for combo in combinations(range(phages), min(k, phages)):
        cov = _coverage(Y, list(combo))
        if cov > best_cov:
            best, best_cov = combo, cov
    return {
        "selected": list(best) if best else [],
        "coverage": round(best_cov / hosts, 4),
        "covered_hosts": best_cov,
        "n_hosts": hosts,
    }
