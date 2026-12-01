# Phage Therapy Prediction Platform

**V0.1.1 . research prototype . not for clinical use**

Given a bacterial host and a panel of candidate phages, this prototype returns five outputs: whether a phage can infect, an infection-efficiency estimate, an escape-risk estimate, a killing-magnitude estimate, and a therapy-feasibility score. It also provides fast top-k matching and an active-learning loop.

> V0.1.1 is a runnable research prototype, not a medical device. Only host-range prediction is trained on real labels. EOP, escape, killing and feasibility are priors or simulations and are flagged `provisional`.

---

## Status

| Capability | Status |
|---|---|
| Host-range prediction / top-k ranking | OK real labels, reproducible results |
| EOP estimation | WARN prior calibrated on Arthrobacter (median 0.08), not a general model |
| Escape risk | WARN prior score plus a data contract; no public time-series labels |
| Killing magnitude | WARN PD simulation, not calibrated against time-kill data |
| Therapy feasibility | WARN weighted score + evidence level, returns `provisional` |
| Active learning | OK uncertainty sampling + SQLite feedback store |
| Immune interference | WARN heuristic; IC50 1:200, route/prior-IgG weights |
| Safety screen | OK PhiSpy for bacterial hosts, AMRFinderPlus; phage genomes use annotations |
| Uncertainty | OK ECE 0.015 after isotonic; conformal coverage 89.4% |
| Detectability design | OK POD ceiling and minimum detectable EOP (not a predictor) |
| Panel calibration | OK isotonic calibration, ECE 0.24 -> 0.02 |
| Zero-shot cross-panel | NO three strategies failed (see `docs/gap-closing.md`) |

---

## Quickstart

```bash
python -m venv .venv
# Windows
.venv\Scripts\activate
# Linux / macOS
source .venv/bin/activate

pip install -r requirements.txt

# end-to-end demo
python scripts/demo.py

# rank phages for a host
python -m phageai.cli match --host 16 --top 5

# predict one pair
python -m phageai.cli predict --phage Roth27 --host 16 --moi 1.0
```

Example output:

```json
[
  {"phage": "Roth27", "p_infect": 0.7067},
  {"phage": "Roth23", "p_infect": 0.7045}
]
```

`p_infect` means "worth a spot test", not "clinically effective". EOP, escape, killing and feasibility are priors or simulations in V0.1.0; the output carries `provisional: true`.

---

## What is included

- `phageai/`
  - `core.py`: data loading, pair features, host-range model, EOP/escape/killing priors, feasibility scoring, active learning, SQLite
  - `cli.py`: `match`, `predict`, `active`, `seed`, `detectability`, `detectability-floor`, `detectability-sweep`
  - `immunity.py`: anti-phage antibody neutralisation, second-order clearance, route/prior-IgG risk
  - `safety.py`: PhiSpy (bacterial host) and AMRFinderPlus parsers; phage-genome annotation screen
  - `uncertainty.py`: ECE, reliability curve, split-conformal prediction, isotonic calibration
  - `pkpd.py`: second-order clearance plus Hill killing
  - `cocktail.py`: greedy and exact host-coverage selection
  - `detectability.py`: POD ceiling and minimum detectable EOP (design utility, not a predictor)
- `scripts/demo.py`: end-to-end demo
- `data/kleb/features.npz`: cached features for the KlebPhaCol panel (63 hosts x 52 phages, 3,276 pairs)
- `results/`: metric summaries for the experiments
- `docs/`: English method notes (architecture, SRA audit, gap closing)
- `tests/`: three smoke tests

Raw genomes and the full experimental scripts are not distributed with this release. See `data/README.md`.

---

## Data

The main panel is the public Klebsiella phage-host interaction collection:

- `fultonbio/Catalysis-Dataset` -> `KlebPhaCol` (63 x 52)
- `HostBuster` (121 x 74) and `Rotman` (20 x 45) are used for cross-panel experiments

This repository ships **derived features only**, not raw FASTA files. Sources and license caveats are in `data/README.md`.

---

## Key results

Single panel (KlebPhaCol, ESM-2 8M + 6-mer):

| Split | AUROC | AUPRC | top-3 |
|---|---|---|---|
| Random 5-fold | 0.817 | 0.522 | 0.544 |
| Leave-one-phage-out | 0.828 | 0.477 | 0.421 |
| Leave-one-host-out | 0.551 | 0.202 | 0.465 |

Other findings:

- **ESM-2 650M did not help**: AUROC difference < 0.002 (`results/host_range_8m.json`).
- **More panels did not automatically help**: 13,130 pairs, random 0.727, leave-one-panel 0.55-0.62.
- **Zero-shot cross-panel failed**: CORAL, per-panel standardisation and routing were all worse than the global model.
- **Few-shot needs ~250 target labels**: Rotman rose from 0.580 to 0.738.
- **Prospective selection by probability, not uncertainty**: top-50 hit rate 0.64/0.66/0.77, 1.8-3.5x random.
- **Calibration works**: ECE from 0.24 to 0.02.

See `results/` and `docs/`.

---

## Repository layout

```text
phage-therapy-platform/
|-- phageai/            # core package
|-- scripts/demo.py     # end-to-end demo
|-- data/kleb/          # cached features (no raw genomes)
|-- results/            # metric summaries
|-- docs/               # architecture, SRA audit, gap closing
|-- tests/              # smoke tests
|-- requirements.txt
|-- CITATION.cff
`-- LICENSE
```

---

## Limitations

1. **Label gap**: measured EOP is scarce; escape and time-kill data are not public.
2. **Cross-panel**: zero-shot transfer is not usable; a new panel needs ~250 labelled pairs for a pilot.
3. **Model scale**: 650M brought no gain; the bottleneck is data, not encoder capacity.
4. **Safety module**: temperate/AMR/virulence screening is not integrated.
5. **Clinical validation**: no prospective cohort; `provisional` results must never be presented as treatment recommendations.
6. **Biosafety**: this repository provides no guidance for host-range expansion, lysis-spectrum engineering or virulence modification.

---

## Citation

```bibtex
@software{phage_therapy_platform_2026,
  author  = {Xbotsd},
  title   = {Phage Therapy Prediction Platform},
  version = {0.1.0},
  year    = {2026},
  url     = {https://github.com/Xbotsd/phage-therapy-platform}
}
```

## License

MIT. See `LICENSE`.

---

*Research prototype. Not a medical device. Do not use for clinical decisions.*
