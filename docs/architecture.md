# Platform Architecture

## Goal

The platform turns phage selection into five separately verifiable outputs:

1. **Can it infect?** - infection probability for a phage-host pair.
2. **How efficiently?** - an EOP estimate.
3. **Will resistance emerge?** - an escape-risk score.
4. **How much killing?** - log10 reduction at a given MOI.
5. **Is therapy feasible?** - a composite score with evidence level and missing-evidence flags.

The point is not to replace experiments, but to rank candidates before experiments.

## What public data supports

| Output | Public data | Current method | Confidence |
|---|---|---|---|
| Host range | Binary matrices from KlebPhaCol, HostBuster, Rotman, Arthrobacter | Sequence features + logistic regression | Higher (labelled, reproducible) |
| EOP | Arthrobacter only; other panels are binary | Calibrated prior + `fit_eop()` hook | Low (needs measurement) |
| Escape risk | Almost no public time series | Prior score + `fit_escape()` hook | Low (needs new data) |
| Killing | Sparse time-kill data | PD simulation from EOP and MOI | Low (needs calibration) |
| Feasibility | Case reports, no structured cohort | Weighted score + evidence level | Exploratory |

## Layers

```text
Data layer      -> Feature layer      -> Model layer        -> Service layer
matrices            phage ESM-2           host range            matching
genomes             host 6-mer / NT       EOP                   pair prediction
literature          pair features         escape                active learning
feedback DB         standardisation       killing (PD)          retraining
                                          feasibility
```

A feedback loop writes experimental results back to SQLite and triggers retraining.

## Data model

| Table | Key fields | Purpose |
|---|---|---|
| `phage` | id, panel, name | phage metadata |
| `host` | id, panel, name | host metadata |
| `interaction` | phage_id, host_id, label, eop, source | known interactions |
| `feedback` | observed_label, observed_eop, observed_kill, note | new experiments, drives retraining |

## Models

### Host range

Features: ESM-2 mean embedding of phage ORFs plus host 6-mer SVD; pair representation `[p, h, p*h, |p-h|]`; L2 logistic regression. Evaluation uses leave-one-phage-out and leave-one-host-out splits.

Reported performance (KlebPhaCol):

| Split | AUROC | top-3 |
|---|---|---|
| Random 5-fold | 0.817 | 0.544 |
| Leave-one-phage-out | 0.828 | 0.421 |
| Leave-one-host-out | 0.551 | 0.465 |

The global AUROC is dominated by host base rates; top-3 within a host is the more useful metric.

### EOP, escape, killing

These are priors or simulations in V0.1.0:

- `EOP ~ 0.45 x p(infect)` in the code; the Arthrobacter measured median is 0.08, so the prior should be lowered.
- `escape = 0.65 x (1 - p) + 0.25 x (1 - evidence)`.
- `log10 kill = 4 x EOP x MOI / (MOI + 0.1)`, clipped to 0-6.

Each module exposes a `fit_*()` hook. Until measured data arrive, their outputs must be marked `simulated`.

### Feasibility

`efficacy = 0.35 x coverage + 0.25 x EOP + 0.20 x (1 - escape) + 0.20 x (kill / 6)`

`confidence` is the evidence level. If confidence < 0.5, the output is `provisional: true` and must not be written as a treatment recommendation.

## Self-learning

Self-learning means **active learning driven by experimental feedback**, not autonomous web scraping:

1. the model scores unlabelled pairs;
2. uncertainty sampling proposes the most informative experiments;
3. results are written to the `feedback` table;
4. the model is retrained and versioned.

A demo with 655 -> 855 labels moved test AUROC from 0.703 to 0.717.

## Demo

```bash
python -m phageai.cli match --host 16 --top 5
python -m phageai.cli predict --phage Roth27 --host 16 --moi 1.0
```

For `Roth27 x 16`: `p_infect = 0.707`, EOP prior 0.318, escape 0.366, killing 1.16 log10, feasibility 0.492 (`low`, `provisional`).

This means "worth a spot test", not "clinically effective".

## Roadmap

| Stage | Time | Goal | Acceptance |
|---|---|---|---|
| 1: usable matching | 0-3 months | two panels + active learning + report | top-10 hit rate, calibration curve |
| 2: efficiency and escape | 3-9 months | EOP, serial-passage escape, time-kill | EOP MAE, escape AUROC |
| 3: prospective validation | 9-18 months | prospective cohort with a lab | prediction-observation agreement, safety |

## Limitations

- Only host range has enough public labels.
- Zero-shot cross-panel transfer does not work.
- No safety module (temperate/AMR/virulence).
- No clinical validation.
