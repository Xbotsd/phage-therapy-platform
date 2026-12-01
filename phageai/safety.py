# -*- coding: utf-8 -*-
"""Rule-based phage genome safety screen.

The module does not run PhiSpy/AMRFinder itself; it consumes annotation strings
(ORF/product names) or hits exported by those tools and returns a transparent
risk band.

Important: PhiSpy is trained on bacterial genomes to find prophages. Applying it
to a phage genome is out of domain and produces false prophage calls (see the T4
control in ``validation/validation_chain.json``). For phage genomes, use
annotation markers (``assess_safety``) or AMRFinderPlus; reserve PhiSpy for the
bacterial host genome.
"""

from __future__ import annotations

import csv
from typing import Dict, Iterable, List, Optional

TEMPERATE = [
    "integrase", "recombinase", "excisionase", "repressor", "cro",
    "transposase", "lysogeny", "prophage", "site-specific",
]
AMR = [
    "beta-lactamase", "bla", "aminoglycoside", "tetracycline", "tetracycline",
    "colistin", "polymyxin", "vancomycin", "macrolide", "erm", "mph",
    "fluoroquinolone", "efflux", "tetA", "tetM", "aac", "ant(", "sul", "dfr",
    "chloramphenicol", "cat", "floR", "mcr",
]
VIRULENCE = [
    "toxin", "hemolysin", "cytotoxin", "enterotoxin", "adhesin", "invasin",
    "siderophore", "secretion system", "capsule", "virulence",
]


def _hits(annotations: Iterable[str], keywords: List[str]) -> List[str]:
    found = []
    for text in annotations:
        low = str(text).lower()
        for kw in keywords:
            if kw in low and kw not in found:
                found.append(kw)
    return found


def _band(temp: List[str], amr: List[str], vir: List[str]) -> Dict:
    score = 0.0
    if temp:
        score += 0.45
    if amr:
        score += 0.40
    if vir:
        score += 0.15
    score = min(score, 1.0)
    if amr or temp:
        band = "high"
    elif vir:
        band = "medium"
    else:
        band = "low"
    reasons = []
    if temp:
        reasons.append("temperate/lysogeny markers: " + ", ".join(temp))
    if amr:
        reasons.append("AMR markers: " + ", ".join(amr))
    if vir:
        reasons.append("virulence markers: " + ", ".join(vir))
    if not reasons:
        reasons.append("no temperate, AMR or virulence marker detected")
    return {
        "band": band,
        "score": round(score, 3),
        "hits": {"temperate": temp, "amr": amr, "virulence": vir},
        "reasons": reasons,
        "note": "rule-based screen; confirm with PhiSpy/AMRFinderPlus before therapy",
    }


def assess_safety(annotations: Iterable[str]) -> Dict:
    """Return a risk band from phage ORF annotations or product names."""
    annotations = list(annotations)
    return _band(_hits(annotations, TEMPERATE),
                 _hits(annotations, AMR),
                 _hits(annotations, VIRULENCE))


def parse_amrfinder(path: str) -> Dict[str, List[str]]:
    """Parse an AMRFinderPlus TSV (v3.x) into AMR and virulence hits."""
    amr, vir = [], []
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            etype = (row.get("Type") or row.get("Element type") or "").strip().lower()
            gene = (row.get("Element symbol") or row.get("Gene symbol") or "").strip()
            cls = (row.get("Class") or "").strip()
            label = gene or cls or "unknown"
            if etype == "amr":
                amr.append(f"{label} ({cls})" if cls and cls != label else label)
            elif etype == "virulence":
                vir.append(label)
    return {"amr": sorted(set(amr)), "virulence": sorted(set(vir))}


def parse_phispy(path: str) -> Dict[str, int]:
    """Parse a PhiSpy output table and count called prophages.

    Supports the common tab-delimited ``phispy_output.txt`` layout, where a
    ``Prophage`` column is present; rows with an empty/zero call are ignored.
    """
    with open(path, encoding="utf-8-sig") as fh:
        lines = [line.rstrip("\n") for line in fh if line.strip()]
    if not lines:
        return {"prophages": 0, "rows": 0}
    header = lines[0].split("\t")

    def _is_int(value: str) -> bool:
        try:
            int(value)
            return True
        except ValueError:
            return False

    # PhiSpy >= 5 writes a headerless table: pp1 <contig> <start> <end> ...
    if len(header) >= 4 and header[0].lower().startswith(("pp", "prophage")) \
            and _is_int(header[2]) and _is_int(header[3]):
        count = sum(1 for line in lines if len(line.split("\t")) >= 4
                    and _is_int(line.split("\t")[2]) and _is_int(line.split("\t")[3]))
        return {"prophages": count, "rows": len(lines)}

    idx = None
    for i, name in enumerate(header):
        if "prophage" in name.lower():
            idx = i
            break
    if idx is None:
        # fallback: count rows that explicitly mention a prophage call
        calls = [line for line in lines[1:] if "prophage" in line.lower()]
        return {"prophages": len(calls), "rows": len(lines) - 1}
    calls = set()
    for line in lines[1:]:
        cells = line.split("\t")
        if idx < len(cells):
            value = cells[idx].strip()
            if value and value not in {"0", "-", "No", "no", "NA"}:
                calls.add(value)
    return {"prophages": len(calls), "rows": len(lines) - 1}


def assess_phage_safety(annotations: Iterable[str], amrfinder_path: Optional[str] = None) -> Dict:
    """Safety screen for a **phage genome**.

    Temperate/lysogeny markers come from annotation strings; AMR and virulence
    hits come from AMRFinderPlus. PhiSpy is deliberately not used here: it is
    trained on bacterial genomes and produces false prophage calls on phage
    genomes (T4 control).
    """
    annotations = list(annotations)
    amr, vir = [], []
    if amrfinder_path:
        hits = parse_amrfinder(amrfinder_path)
        amr.extend(hits["amr"])
        vir.extend(hits["virulence"])
    report = _band(_hits(annotations, TEMPERATE), amr, vir)
    report["inputs"] = {"annotations": len(annotations), "amrfinder": amrfinder_path}
    return report


def assess_host_safety(phispy_path: str, amrfinder_path: Optional[str] = None) -> Dict:
    """Safety screen for a **bacterial host genome** (prophage background)."""
    temp = []
    pp = parse_phispy(phispy_path)
    if pp["prophages"] > 0:
        temp.append(f"{pp['prophages']} prophage region(s)")
    amr, vir = [], []
    if amrfinder_path:
        hits = parse_amrfinder(amrfinder_path)
        amr.extend(hits["amr"])
        vir.extend(hits["virulence"])
    report = _band(temp, amr, vir)
    report["inputs"] = {"phispy": phispy_path, "amrfinder": amrfinder_path}
    return report


def assess_safety_from_outputs(
    phispy_path: Optional[str] = None,
    amrfinder_path: Optional[str] = None,
) -> Dict:
    """Deprecated combined interface; PhiSpy is for bacterial hosts only."""
    return assess_host_safety(phispy_path, amrfinder_path)
