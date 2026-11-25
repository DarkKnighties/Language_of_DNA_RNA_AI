# Experiment 3 — Step 02: k-mer baselines, real vs shuffled

Train: 80 training genomes. Test: 20 held-out genomes. CI: bootstrap over test genomes.

## Sanity checks

- real_vs_mono, k in [1]: AUC range 0.500–0.500 (should be ~0.5 by construction)
- real_vs_di, k in [1, 2]: AUC range 0.500–0.500 (should be ~0.5 by construction)
- real_vs_tri, k in [1, 2, 3]: AUC range 0.500–0.500 (should be ~0.5 by construction)
- real_vs_tetra, k in [1, 2, 3, 4]: AUC range 0.500–0.500 (should be ~0.5 by construction)
- real_vs_penta, k in [1, 2, 3, 4, 5]: AUC range 0.500–0.500 (should be ~0.5 by construction)

## Test ROC-AUC

| task | model | length | k=1 | k=2 | k=3 | k=4 | k=5 | k=6 |
|---|---|---|---|---|---|---|---|---|
| real_vs_di | LR | 200 | 0.500 | 0.500 | 0.913 | 0.963 | 0.974 | 0.977 |
| real_vs_di | LR | 500 | 0.500 | 0.500 | 0.984 | 0.995 | 0.997 | 0.995 |
| real_vs_mono | LR | 200 | 0.500 | 0.921 | 0.974 | 0.986 | 0.989 | 0.988 |
| real_vs_mono | LR | 500 | 0.500 | 0.981 | 0.997 | 0.999 | 0.999 | 0.999 |
| real_vs_penta | LR | 200 | 0.500 | 0.500 | 0.500 | 0.500 | 0.500 | 0.608 |
| real_vs_penta | LR | 500 | 0.500 | 0.500 | 0.500 | 0.500 | 0.500 | 0.770 |
| real_vs_tetra | LR | 200 | 0.500 | 0.500 | 0.500 | 0.500 | 0.750 | 0.826 |
| real_vs_tetra | LR | 500 | 0.500 | 0.500 | 0.500 | 0.500 | 0.893 | 0.943 |
| real_vs_tri | LR | 200 | 0.500 | 0.500 | 0.500 | 0.861 | 0.918 | 0.935 |
| real_vs_tri | LR | 500 | 0.500 | 0.500 | 0.500 | 0.961 | 0.984 | 0.983 |

Figures: `auc_vs_k.png`, `pca_L*_k*.png`.
