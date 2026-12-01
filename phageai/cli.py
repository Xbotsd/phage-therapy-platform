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
    p.add_argument("--route", default="intravenous",
                   choices=["intravenous", "intraperitoneal", "intramuscular", "oral", "topical", "inhaled"])
    p.add_argument("--titer", type=float, default=0.0, help="anti-phage antibody titre (arbitrary units)")
    p.add_argument("--ic50", type=float, default=200.0, help="half-maximal neutralisation titre")
    p.add_argument("--prior-igg", type=float, default=0.3, help="assumed fraction with pre-existing IgG")
    p.add_argument("--morphotype", default="myovirus",
                   choices=["myovirus", "siphovirus", "podovirus", "filamentous"])
    p.add_argument("--unpurified", action="store_true", help="crude lysate, higher innate activation")

    d = sub.add_parser("detectability", help="POD ceiling for an EOP assay")
    d.add_argument("--eop", type=float, default=0.08)
    d.add_argument("--lod", type=float, default=1e-3)
    d.add_argument("--sigma", type=float, default=0.5, help="log10 assay noise")
    d.add_argument("--n", type=int, default=3, help="independent looks")
    d.add_argument("--alpha", type=float, default=0.05)

    s = sub.add_parser("detectability-sweep", help="design table across EOP values")
    s.add_argument("--sigma", type=float, default=0.5, help="log10 assay noise")
    s.add_argument("--n", type=int, default=1, help="independent looks")
    s.add_argument("--lod", type=float, default=1e-3)
    s.add_argument("--eops", default="0.001,0.002,0.005,0.01,0.02,0.05,0.08,0.1")

    f = sub.add_parser("detectability-floor", help="minimum detectable EOP vs replicates")
    f.add_argument("--sigma", type=float, default=0.5, help="log10 assay noise")
    f.add_argument("--lod", type=float, default=1e-3)
    f.add_argument("--power", type=float, default=0.8)
    f.add_argument("--ns", default="1,2,3,5,7,10,20")

    a = sub.add_parser("active", help="simulate active learning")
    a.add_argument("--panel", default="kleb", choices=["kleb", "hb"])
    a.add_argument("--rounds", type=int, default=6)

    s = sub.add_parser("seed", help="seed SQLite from a panel")
    s.add_argument("--panel", default="kleb", choices=["kleb", "hb"])

    args = ap.parse_args()
    panel = load_panel(args.panel) if getattr(args, "panel", None) else None

    if args.cmd == "match":
        model = HostRangeModel(panel)
        if args.host not in panel.hosts:
            raise SystemExit(f"host not in panel: {args.host}")
        ranking = model.rank(panel.hosts.index(args.host))[: args.top]
        print(json.dumps([{"phage": n, "p_infect": round(p, 4)} for n, p in ranking],
                         ensure_ascii=False, indent=2))
    elif args.cmd == "predict":
        model = HostRangeModel(panel)
        print(json.dumps(predict_pair(
            model, args.phage, args.host, args.moi,
            route=args.route, anti_phage_titer=args.titer, ic50=args.ic50,
            prior_igg=args.prior_igg, purified=not args.unpurified,
            morphotype=args.morphotype,
        ), ensure_ascii=False, indent=2))
    elif args.cmd == "detectability":
        from .detectability import eop_detectability
        print(json.dumps(eop_detectability(args.eop, args.lod, args.sigma, args.n, args.alpha),
                         ensure_ascii=False, indent=2))
    elif args.cmd == "detectability-sweep":
        from .detectability import eop_sweep
        eops = [float(x) for x in args.eops.split(",") if x.strip()]
        print(json.dumps(eop_sweep(eops, args.lod, args.sigma, args.n),
                         ensure_ascii=False, indent=2))
    elif args.cmd == "detectability-floor":
        from .detectability import floor_sweep
        ns = [int(x) for x in args.ns.split(",") if x.strip()]
        print(json.dumps(floor_sweep(ns, args.lod, args.sigma, args.power),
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
