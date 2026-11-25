# -*- coding: utf-8 -*-
"""End-to-end demo of the phage-therapy platform prototype."""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from phageai.core import (  # noqa: E402
    active_learning,
    init_db,
    load_panel,
    predict_pair,
    seed_db,
    HostRangeModel,
)

OUT = ROOT / "out"
OUT.mkdir(exist_ok=True)

panel = load_panel("kleb")
model = HostRangeModel(panel)
conn = init_db(OUT / "phage.db")
seed_db(conn, panel, "KlebPhaCol")

host = panel.hosts[0]
ranking = model.rank(panel.hosts.index(host))
print(f"panel={panel.name} hosts={panel.n_host} phages={panel.n_phage}")
print(f"host={host}")
print("top-8 phages:")
for name, p in ranking[:8]:
    print(f"  {name:12s} {p:.3f}")

top_phage = ranking[0][0]
detail = predict_pair(model, top_phage, host)
print("\npair detail:")
print(json.dumps(detail, ensure_ascii=False, indent=2))

print("\nactive learning:")
history = active_learning(panel, rounds=6, query_size=40)
for row in history:
    print(row)

with open(OUT / "demo.json", "w", encoding="utf-8") as fh:
    json.dump({"host": host, "ranking": ranking[:10], "detail": detail, "active": history},
              fh, ensure_ascii=False, indent=2)
print("\nsaved", OUT / "demo.json")
