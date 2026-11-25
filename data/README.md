# Data

V0.1.0 distributes **derived features only**; raw genomes are not included.

## Included

`kleb/features.npz` — cached features for the KlebPhaCol panel:

| key | shape | meaning |
|---|---|---|
| `hosts` | 63 | host IDs |
| `phages` | 52 | phage IDs |
| `host_svd` | 63 × 32 | host 6-mer SVD |
| `phage_svd` | 52 × 32 | phage 6-mer SVD |
| `phage_esm` | 52 × 320 | ESM-2 8M mean embedding |
| `Y` | 63 × 52 | 0/1 host-range matrix |

## Sources

- **KlebPhaCol**: `fultonbio/Catalysis-Dataset`, `KlebPhaCol` folder (host-major matrix and genome panels).
- **HostBuster**: same repository, `HostBuster` folder (121 × 74); used for cross-panel experiments, not distributed here.
- **Rotman**: same repository, `Rotman` folder (20 × 45); same.
- **Arthrobacter**: `veganm/ArthrobacterPhageHostRange` (MIT), used for the EOP distribution and the early demo.

## License caveat

The `Catalysis-Dataset` repository does **not** carry a license. The underlying data come from published studies; confirm the original papers and repository terms before redistribution or commercial use. This repository contains only derived numeric features, not raw sequences.

## Regenerating features

The full pipeline requires raw FASTA files and the experimental scripts (not part of V0.1.0):

1. download the panel FASTA files;
2. six-frame ORF scan, keep the 40 longest ORFs;
3. encode with ESM-2 8M and mean-pool;
4. compute genome 6-mer frequencies and a joint 32-dimensional SVD;
5. save with the keys used in `features.npz`.
