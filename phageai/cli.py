# -*- coding: utf-8 -*-
"""Command-line interface for the phage-therapy prototype."""

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from phageai.core import (  # noqa: E402
    HostRangeModel,
    active_learning,
    init_db,
    load_panel,
    predict_pair,
    seed_db,
)


def main() -> None:
    ap = argparse.ArgumentParser(prog="phageai")
    sub = ap.add_subparsers(dest="cmd", required=True)

    m = sub.add_parser("match", help="rank phages for a host")
    m.add_argument("--panel", default="kleb", choices=["kleb", "hb"])
    m.add_argument("--host", required=True)
    m.add_argument("--top", type=int, default=10)

    p = sub.add_parser("predict", help="predict one phage-host pair")
    p.add_argument("--panel", default="kleb", choices=["kleb", "hb"])
    p.add_argument("--phage", required=True)
    p.add_argument("--host", required=True)
    p.add_argument("--moi", type=float, default=1.0)

    a = sub.add_parser("active", help="simulate active learning")
    a.add_argument("--panel", default="kleb", choices=["kleb", "hb"])
    a.add_argument("--rounds", type=int, default=6)

    s = sub.add_parser("seed", help="seed SQLite from a panel")
    s.add_argument("--panel", default="kleb", choices=["kleb", "hb"])

    args = ap.parse_args()
    panel = load_panel(args.panel)

    if args.cmd == "match":
        model = HostRangeModel(panel)
        if args.host not in panel.hosts:
            raise SystemExit(f"host not in panel: {args.host}")
        ranking = model.rank(panel.hosts.index(args.host))[: args.top]
        print(json.dumps([{"phage": n, "p_infect": round(p, 4)} for n, p in ranking],
                         ensure_ascii=False, indent=2))
    elif args.cmd == "predict":
        model = HostRangeModel(panel)
        print(json.dumps(predict_pair(model, args.phage, args.host, args.moi),
                         ensure_ascii=False, indent=2))
    elif args.cmd == "active":
        print(json.dumps(active_learning(panel, rounds=args.rounds), ensure_ascii=False, indent=2))
    elif args.cmd == "seed":
        out = ROOT / "out"
        out.mkdir(exist_ok=True)
        conn = init_db(out / "phage.db")
        seed_db(conn, panel, args.panel)
        print(f"seeded {len(panel.phages)} phages x {len(panel.hosts)} hosts")


if __name__ == "__main__":
    main()
