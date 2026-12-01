# -*- coding: utf-8 -*-
"""Minimal PK/PD simulator coupling second-order clearance and bacterial kill."""

from __future__ import annotations

from typing import Dict, List


def simulate(
    dose: float = 1e9,
    k: float = 1e-9,
    interval: float = 12.0,
    n_doses: int = 3,
    duration: float = 72.0,
    dt: float = 0.25,
    ec50: float = 1e7,
    kmax: float = 0.3,
    threshold: float = 1e7,
    max_kill: float = 6.0,
) -> Dict:
    """Simulate phage concentration and cumulative log10 kill.

    Clearance is second-order between doses: ``C <- C / (1 + C*k*dt)``.
    Kill rate follows a Hill-1 function of concentration.
    """
    t = 0.0
    c = 0.0
    kill = 0.0
    shots = n_doses
    next_dose = 0.0
    time_above = 0.0
    peak = 0.0
    series: List[Dict] = []

    while t <= duration + 1e-9:
        if shots > 0 and t >= next_dose - 1e-9:
            c += dose
            shots -= 1
            next_dose += interval
        peak = max(peak, c)
        rate = kmax * c / (c + ec50) if c > 0 else 0.0
        series.append({"t": round(t, 2), "c": c, "kill": kill})
        if c >= threshold:
            time_above += dt
        c = c / (1.0 + c * k * dt)
        kill = min(kill + rate * dt, max_kill)
        t += dt

    return {
        "peak": peak,
        "time_above_threshold": round(time_above, 2),
        "final_kill_log10": round(kill, 3),
        "series": series,
        "params": {
            "dose": dose, "k": k, "interval": interval, "n_doses": n_doses,
            "duration": duration, "ec50": ec50, "kmax": kmax, "threshold": threshold,
            "max_kill": max_kill,
        },
    }


def summarize(result: Dict) -> Dict:
    return {
        "peak": result["peak"],
        "time_above_threshold": result["time_above_threshold"],
        "final_kill_log10": result["final_kill_log10"],
    }
