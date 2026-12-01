# -*- coding: utf-8 -*-
"""Core prototype for the phage-therapy prediction platform.

Honest scope:
- Host range: learned from public binary matrices (KlebPhaCol, HostBuster).
- EOP / escape / kill: public labels are sparse or absent. The prototype exposes
  the interfaces and uses calibrated priors + a PD simulation, clearly flagged.
"""

from __future__ import annotations

import json
import os
import sqlite3
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

from .immunity import immune_interference_risk, neutralization_fraction

ROOT = Path(os.environ.get("PHAGE_DATA_DIR", Path(__file__).resolve().parents[1] / "data"))
PANELS = {
    "kleb": ROOT / "kleb" / "features.npz",
    "hb": ROOT / "hb" / "features.npz",
}


@dataclass
class Panel:
    name: str
    hosts: List[str]
    phages: List[str]
    Y: np.ndarray  # host x phage
    host_feat: np.ndarray
    phage_feat: np.ndarray

    @property
    def n_host(self) -> int:
        return len(self.hosts)

    @property
    def n_phage(self) -> int:
        return len(self.phages)


def load_panel(name: str) -> Panel:
    z = np.load(PANELS[name], allow_pickle=True)
    host_feat = z["host_svd"]
    phage_feat = np.hstack([z["phage_svd"], z["phage_esm"]])
    return Panel(
        name=name,
        hosts=[str(x) for x in z["hosts"]],
        phages=[str(x) for x in z["phages"]],
        Y=z["Y"].astype(int),
        host_feat=host_feat,
        phage_feat=phage_feat,
    )


def pair_features(panel: Panel, phage_idx: np.ndarray, host_idx: np.ndarray) -> np.ndarray:
    p = panel.phage_feat[phage_idx]
    h = panel.host_feat[host_idx]
    d = h.shape[1]
    return np.hstack([p, h, p[:, :d] * h, np.abs(p[:, :d] - h)])


class HostRangeModel:
    """Pairwise binary classifier with a sequence-feature interface."""

    def __init__(self, panel: Panel):
        self.panel = panel
        rows = [(i, j) for j in range(panel.n_host) for i in range(panel.n_phage)]
        P = np.array([i for i, j in rows])
        H = np.array([j for i, j in rows])
        X = pair_features(panel, P, H)
        y = np.array([panel.Y[j, i] for i, j in rows])
        self.scaler = StandardScaler().fit(X)
        self.clf = LogisticRegression(C=0.05, max_iter=5000, class_weight="balanced")
        self.clf.fit(self.scaler.transform(X), y)

    def predict(self, phage_idx: int, host_idx: int) -> float:
        X = pair_features(self.panel, np.array([phage_idx]), np.array([host_idx]))
        return float(self.clf.predict_proba(self.scaler.transform(X))[0, 1])

    def rank(self, host_idx: int) -> List[Tuple[str, float]]:
        idx = np.arange(self.panel.n_phage)
        X = pair_features(self.panel, idx, np.full_like(idx, host_idx))
        p = self.clf.predict_proba(self.scaler.transform(X))[:, 1]
        order = np.argsort(-p)
        return [(self.panel.phages[i], float(p[i])) for i in order]


# --------------------------------------------------------------------------
# Priors for outputs without enough public labels
# --------------------------------------------------------------------------
def eop_prior(host_range_prob: float, base: float = 0.45) -> float:
    """EOP is only weakly observed publicly; use a calibrated prior."""
    return float(np.clip(base * host_range_prob, 0.0, 1.0))


def escape_risk(host_range_prob: float, evidence_level: float = 0.3) -> float:
    """Resistance/escape is not directly labelled in public matrices.

    Prior: lower infection probability and weaker evidence -> higher escape risk.
    """
    return float(np.clip(0.65 * (1 - host_range_prob) + 0.25 * (1 - evidence_level), 0, 1))


def kill_log10(eop: float, moi: float = 1.0, max_log: float = 6.0) -> float:
    """Toy PD model: log10 reduction as a function of EOP and MOI."""
    if eop <= 0:
        return 0.0
    value = 4.0 * eop * (moi / (moi + 0.1))
    return float(np.clip(value, 0.0, max_log))


def feasibility(host_range_prob: float, eop: float, escape: float, kill: float,
                evidence_level: float, immune_risk: float = 0.0) -> Dict:
    coverage = host_range_prob
    efficiency = eop
    escape_safety = 1 - escape
    kill_norm = min(kill / 6.0, 1.0)
    efficacy = 0.35 * coverage + 0.25 * efficiency + 0.20 * escape_safety + 0.20 * kill_norm
    confidence = evidence_level
    reasons = []
    if coverage < 0.3:
        reasons.append("coverage low: host-range probability < 0.3")
    if escape > 0.7:
        reasons.append("escape risk high: prior > 0.7")
    if confidence < 0.5:
        reasons.append("evidence weak: no measured EOP or resistance data")
    if kill < 1.0:
        reasons.append("predicted killing < 1 log10")
    if immune_risk >= 0.6:
        reasons.append("immune interference risk high: consider local delivery or serum neutralisation testing")
    label = "high" if efficacy >= 0.7 else ("medium" if efficacy >= 0.5 else "low")
    return {
        "efficacy_score": round(float(efficacy), 3),
        "class": label,
        "confidence": round(float(confidence), 2),
        "provisional": bool(confidence < 0.5),
        "reasons": reasons,
        "missing": [
            "measured EOP",
            "resistance/escape time series",
            "bacterial kill kinetics",
            "phage genome safety (temperate/AMR genes)",
            "anti-phage IgG / serum neutralisation",
        ],
    }


def predict_pair(model: HostRangeModel, phage: str, host: str, moi: float = 1.0,
                 route: str = "intravenous", anti_phage_titer: float = 0.0,
                 ic50: float = 200.0, prior_igg: float = 0.3,
                 purified: bool = True, morphotype: str = "myovirus") -> Dict:
    panel = model.panel
    pi = panel.phages.index(phage)
    hi = panel.hosts.index(host)
    p = model.predict(pi, hi)
    eop = eop_prior(p)
    esc = escape_risk(p)
    immune = immune_interference_risk(route, prior_igg=prior_igg,
                                      purified=purified, morphotype=morphotype)
    neutralization = neutralization_fraction(anti_phage_titer, ic50)
    eop_effective = eop * (1.0 - neutralization)
    kill = kill_log10(eop_effective, moi)
    ev = 0.3  # binary matrix only
    return {
        "panel": panel.name,
        "phage": phage,
        "host": host,
        "host_range_prob": round(p, 4),
        "eop_pred": round(eop, 4),
        "eop_effective": round(eop_effective, 4),
        "escape_risk": round(esc, 4),
        "kill_log10": round(kill, 3),
        "immune_interference": immune,
        "neutralization": round(neutralization, 4),
        "feasibility": feasibility(p, eop_effective, esc, kill, ev, immune["score"]),
        "evidence_level": ev,
    }


# --------------------------------------------------------------------------
# Active learning (self-learning loop)
# --------------------------------------------------------------------------
def active_learning(panel: Panel, rounds: int = 6, query_size: int = 40,
                    seed: int = 42) -> List[Dict]:
    rng = np.random.default_rng(seed)
    rows = [(i, j) for j in range(panel.n_host) for i in range(panel.n_phage)]
    P = np.array([i for i, j in rows])
    H = np.array([j for i, j in rows])
    X = pair_features(panel, P, H)
    y = np.array([panel.Y[j, i] for i, j in rows])

    order = rng.permutation(len(rows))
    test_idx = order[: max(200, len(rows) // 5)]
    pool_idx = order[max(200, len(rows) // 5):]
    init = rng.choice(pool_idx, size=max(50, len(pool_idx) // 4), replace=False)
    labeled = set(init.tolist())
    pool = [k for k in pool_idx if k not in labeled]

    scaler = StandardScaler().fit(X)
    Xs = scaler.transform(X)

    history = []
    for r in range(rounds):
        lab = np.array(sorted(labeled))
        clf = LogisticRegression(C=0.05, max_iter=3000, class_weight="balanced")
        clf.fit(Xs[lab], y[lab])
        auc = roc_auc_score(y[test_idx], clf.predict_proba(Xs[test_idx])[:, 1])
        history.append({"round": r, "labeled": len(labeled), "test_auroc": round(float(auc), 4)})
        if not pool:
            break
        pool_arr = np.array(pool)
        prob = clf.predict_proba(Xs[pool_arr])[:, 1]
        uncertainty = 1 - np.abs(2 * prob - 1)
        pick = pool_arr[np.argsort(-uncertainty)[:query_size]]
        labeled.update(pick.tolist())
        pool = [k for k in pool if k not in set(pick.tolist())]
    return history


# --------------------------------------------------------------------------
# SQLite persistence (metadata + feedback)
# --------------------------------------------------------------------------
def init_db(path: Path) -> sqlite3.Connection:
    conn = sqlite3.connect(path)
    conn.executescript(
        """
        CREATE TABLE IF NOT EXISTS phage (
            id TEXT PRIMARY KEY, panel TEXT, name TEXT
        );
        CREATE TABLE IF NOT EXISTS host (
            id TEXT PRIMARY KEY, panel TEXT, name TEXT
        );
        CREATE TABLE IF NOT EXISTS interaction (
            phage_id TEXT, host_id TEXT, panel TEXT,
            label INTEGER, eop REAL, source TEXT,
            PRIMARY KEY (phage_id, host_id, panel)
        );
        CREATE TABLE IF NOT EXISTS feedback (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            phage_id TEXT, host_id TEXT, panel TEXT,
            observed_label INTEGER, observed_eop REAL,
            observed_kill REAL, note TEXT,
            created_at TEXT DEFAULT CURRENT_TIMESTAMP
        );
        """
    )
    return conn


def seed_db(conn: sqlite3.Connection, panel: Panel, source: str) -> None:
    conn.executemany(
        "INSERT OR REPLACE INTO phage(id, panel, name) VALUES (?, ?, ?)",
        [(p, panel.name, p) for p in panel.phages],
    )
    conn.executemany(
        "INSERT OR REPLACE INTO host(id, panel, name) VALUES (?, ?, ?)",
        [(h, panel.name, h) for h in panel.hosts],
    )
    rows = []
    for j, h in enumerate(panel.hosts):
        for i, p in enumerate(panel.phages):
            rows.append((p, h, panel.name, int(panel.Y[j, i]), None, source))
    conn.executemany(
        "INSERT OR REPLACE INTO interaction(phage_id, host_id, panel, label, eop, source) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        rows,
    )
    conn.commit()
