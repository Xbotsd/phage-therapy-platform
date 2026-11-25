# Closing Three Gaps: Labels, Cross-Panel, Prospective Validation

Two gaps can be advanced computationally; one can only be closed with experiments.

## Gap 1: Labels

### EOP has a distribution, not a general model

Arthrobacter provides 75 usable EOP values. The distribution is strongly right-skewed:

| Statistic | Value |
|---|---|
| Median | 0.080 |
| Interquartile range | 0.003 - 0.362 |
| Fraction > 0.5 | 20% |
| Maximum | 6.75 |

The platform prior of 0.45 is therefore about five times too high; the typical positive pair has an EOP near 0.08. The prior should be lowered and re-estimated per panel.

### Escape and time-kill: a data contract, not a fake label

There are no comparable public time-series or time-kill datasets. Instead of inventing labels, the project defines a data contract:

| Field | Escape experiment | Time-kill experiment |
|---|---|---|
| Unit | phage x host pair | phage x host pair |
| Design | serial passage, 7-14 days | MOI 0.1 / 1 / 10, 0-24 h |
| Measurements | daily CFU, phage titre, resistance frequency | CFU/mL, PFU/mL, growth curve |
| Sequencing | whole-genome sequencing of resistant mutants | optional |
| Replication | >= 3 biological replicates per pair | >= 3 replicates per condition |

Until this contract is fulfilled, escape and killing must be marked `simulated` and excluded from the evidence component of feasibility.

## Gap 2: Cross-panel

### Zero-shot strategies all failed

| Strategy | KlebPhaCol | HostBuster | Rotman |
|---|---|---|---|
| Global model (raw) | 0.617 | 0.549 | 0.581 |
| CORAL | 0.551 | 0.504 | 0.618 |
| Per-panel standardisation | 0.597 | 0.523 | 0.550 |
| Nearest-panel routing | 0.609 | 0.515 | 0.570 |

### The usable strategy: a small target panel

Give the target panel `k` labelled pairs and train a target-specific model; `k = 0` is source-panel transfer.

| Panel | k=0 | k=25 | k=50 | k=100 | k=250 |
|---|---|---|---|---|---|
| KlebPhaCol | 0.620 | 0.560 | 0.563 | 0.586 | 0.645 |
| HostBuster | 0.547 | 0.525 | 0.535 | 0.546 | 0.582 |
| Rotman | 0.580 | 0.603 | 0.649 | 0.670 | 0.738 |

Ten to fifty labels are unreliable and can be worse than transfer; about 250 labels are needed to beat the source model consistently. The honest statement is not "zero-shot generalisation" but "**a new panel needs a pilot of about 250 labelled pairs**".

## Gap 3: Prospective validation

### Simulated prospective selection

A 30% hold-out is used as a "prospective batch"; the model is trained on the rest. Fifty pairs are selected by predicted probability, by uncertainty, or at random, and the true positive rate is measured over 20 repeats.

| Panel | By probability | By uncertainty | Random | Lift |
|---|---|---|---|---|
| KlebPhaCol | 0.657 | 0.198 | 0.187 | 3.5x |
| HostBuster | 0.640 | 0.254 | 0.207 | 3.1x |
| Rotman | 0.774 | 0.471 | 0.430 | 1.8x |

Selection by probability is the right strategy for validation; uncertainty sampling is for model improvement, not for maximising hit rate.

### Prospective protocol

1. **Stage 1**: spot-test the top 20 predicted phages per host; expected hit rate ~ 0.6.
2. **Stage 2**: write results back to `feedback`, recalibrate per panel; retrain after >= 250 pairs per panel.
3. **Stage 3**: run time-kill and escape experiments on high-feasibility pairs to validate efficacy, not only infection.
4. **Endpoints**: top-20 hit rate, ECE, time-kill success rate - not AUROC alone.

## Conclusion

**Closed**: EOP distribution and prior correction; the few-shot cross-panel strategy and its sample-size requirement; the prospective selection strategy and protocol.

**Not closed**: real escape and time-kill labels; zero-shot cross-panel transfer; clinical efficacy. These require experiments, not algorithms.
