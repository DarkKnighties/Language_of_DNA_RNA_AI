# Experiment 3 — Step 02: k-mer baselines, real vs shuffled

Train: 80 training genomes. Test: 20 held-out genomes. CI: bootstrap over test genomes.

## Sanity checks

- real_vs_mono, k in [1]: AUC range 0.500–0.500 (should be ~0.5 by construction)
- real_vs_di, k in [1, 2]: AUC range 0.500–0.500 (should be ~0.5 by construction)

## Test ROC-AUC

| task | model | length | k=1 | k=2 | k=3 | k=4 | k=5 | k=6 |
|---|---|---|---|---|---|---|---|---|
| real_vs_di | LR | 200 | 0.500 | 0.500 | 0.922 | 0.965 | 0.976 | 0.980 |
| real_vs_di | LR | 1000 | 0.500 | 0.500 | 0.997 | 1.000 | 1.000 | 1.000 |
| real_vs_di | LR | 5000 | 0.500 | 0.500 | 1.000 | 1.000 | 1.000 | 1.000 |
| real_vs_mono | LR | 200 | 0.500 | 0.927 | 0.977 | 0.988 | 0.991 | 0.992 |
| real_vs_mono | LR | 1000 | 0.500 | 0.994 | 1.000 | 1.000 | 1.000 | 1.000 |
| real_vs_mono | LR | 5000 | 0.500 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |

Figures: `auc_vs_k.png`, `pca_L*_k*.png`.
