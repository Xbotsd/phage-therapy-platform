# -*- coding: utf-8 -*-
"""Calibration and split-conformal uncertainty for host-range predictions."""

from __future__ import annotations

from typing import Dict, List

import numpy as np
from sklearn.isotonic import IsotonicRegression
from sklearn.model_selection import StratifiedKFold


def ece(y_true, p_pred, bins: int = 10) -> float:
    y = np.asarray(y_true, dtype=float)
    p = np.asarray(p_pred, dtype=float)
    idx = np.minimum((p * bins).astype(int), bins - 1)
    total = 0.0
    for b in range(bins):
        m = idx == b
        if m.any():
            total += m.mean() * abs(y[m].mean() - p[m].mean())
    return float(total)


def reliability_curve(y_true, p_pred, bins: int = 10) -> Dict[str, List[float]]:
    y = np.asarray(y_true, dtype=float)
    p = np.asarray(p_pred, dtype=float)
    idx = np.minimum((p * bins).astype(int), bins - 1)
    centers, observed, counts = [], [], []
    for b in range(bins):
        m = idx == b
        if m.any():
            centers.append(float(p[m].mean()))
            observed.append(float(y[m].mean()))
            counts.append(int(m.sum()))
    return {"predicted": centers, "observed": observed, "count": counts}


def conformal_threshold(y_cal, p_cal, alpha: float = 0.1) -> float:
    """Split-conformal threshold for binary labels.

    Nonconformity of a labelled point is ``1 - p(true class)``. The returned
    quantile gives marginal coverage ``1 - alpha``.
    """
    y = np.asarray(y_cal, dtype=int)
    p = np.asarray(p_cal, dtype=float)
    scores = np.where(y == 1, 1.0 - p, p)
    n = len(scores)
    if n == 0:
        raise ValueError("empty calibration set")
    q = np.quantile(scores, min(1.0, (1 - alpha) * (1 + 1 / n)), method="higher")
    return float(q)


def conformal_set(p1: float, q: float) -> List[int]:
    """Prediction set for one pair given P(y=1) and the conformal threshold."""
    out = []
    if p1 <= q:
        out.append(0)
    if 1.0 - p1 <= q:
        out.append(1)
    return out


def coverage(y_true, sets: List[List[int]]) -> float:
    y = np.asarray(y_true, dtype=int)
    return float(np.mean([y[i] in sets[i] for i in range(len(y))]))


def fit_isotonic(y_cal, p_cal) -> IsotonicRegression:
    """Fit a monotone probability calibrator on a held-out set."""
    return IsotonicRegression(out_of_bounds="clip").fit(
        np.asarray(p_cal, dtype=float), np.asarray(y_cal, dtype=int)
    )


def cross_fitted_isotonic(y, p, n_splits: int = 5, seed: int = 42) -> np.ndarray:
    """Out-of-fold isotonic calibration; avoids using a point to calibrate itself."""
    y = np.asarray(y, dtype=int)
    p = np.asarray(p, dtype=float)
    out = np.zeros_like(p)
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for tr, te in skf.split(p.reshape(-1, 1), y):
        iso = fit_isotonic(y[tr], p[tr])
        out[te] = iso.predict(p[te])
    return out
