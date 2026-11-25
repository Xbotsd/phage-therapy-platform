# Sampling-Rate Audit and Panel Calibration

## Purpose

Two questions:

1. How much do genome-derived features depend on how much sequence was observed?
2. Can cross-panel prediction be made more accurate with domain adaptation and calibration?

## SRA protocol

Genomes were split into 2 kb blocks and randomly retained at 50%, 25% and 12.5%. For each feature, the paired relative deficit is

`d = ||x_f - x_1|| / ||x_1||`

and a descriptive power law `d = C.f^(-p)` was fitted with `leakage_audit.estimator.estimate_order` from `sampling-rate-audit` 2.1.2.

**The exponent is descriptive only.** It is fitted to the audited range and must not be extrapolated.

## Results

Twelve KlebPhaCol phages, mean over phages:

| Feature | f=0.50 | f=0.25 | f=0.125 | fitted p | Verdict |
|---|---|---|---|---|---|
| GC content | 0.005 | 0.008 | 0.009 | 0.48 | stable |
| 6-mer frequency | 0.150 | 0.260 | 0.392 | 0.70 | moderate |
| ESM-2 mean | 0.079 | 0.135 | 0.187 | 0.62 | moderate |
| ORF count | 0.000 | 0.058 | 0.223 | 1.94 | fragile |

Interpretation:

- **GC is safe** across coverage levels.
- **6-mer and ESM** are already 8-15% off at half the genome and 19-39% off at one eighth.
- **ORF count** should only be used on complete assemblies.

Practical rule: if read-level or low-coverage data are used, require >=50% of the genome for 6-mer/ESM and never use ORF counts.

## CORAL domain adaptation

Leave-one-panel-out, source panels aligned to the target with CORAL:

| Target | Raw | CORAL | Change |
|---|---|---|---|
| KlebPhaCol | 0.617 | 0.551 | -0.066 |
| HostBuster | 0.549 | 0.504 | -0.045 |
| Rotman | 0.581 | 0.618 | +0.037 |

CORAL failed on two of three panels. The panel differences are driven by label definitions, experimental protocols and host composition, not by second-order feature statistics. **Do not enable CORAL by default.**

## Panel calibration

60/20/20 train/calibration/test split, isotonic regression on the calibration set:

| Panel | ECE raw | ECE calibrated | Brier raw | Brier calibrated |
|---|---|---|---|---|
| KlebPhaCol | 0.238 | 0.020 | 0.175 | 0.108 |
| HostBuster | 0.242 | 0.016 | 0.212 | 0.144 |
| Rotman | 0.091 | 0.047 | 0.175 | 0.174 |

Isotonic calibration is monotone, so AUROC is unchanged; ECE drops by an order of magnitude and Brier scores improve. This is the most reliable gain so far.

## Implications

- Feature layer: prefer GC and full-assembly 6-mer/ESM; downgrade low-coverage samples.
- Model layer: do not default to CORAL; calibrate within panel first.
- Output layer: every probability should be panel-calibrated; report ECE/Brier alongside AUROC.
- Data layer: record sequencing depth and assembly completeness as feature-confidence metadata.
