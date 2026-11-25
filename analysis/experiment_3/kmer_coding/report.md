# Experiment 3 — Step 02: k-mer baselines, real vs shuffled

Train: 80 training genomes. Test: 20 held-out genomes. CI: bootstrap over test genomes.

## Sanity checks

- real_vs_mono, k in [1]: AUC range 0.500–0.500 (should be ~0.5 by construction)
- real_vs_di, k in [1, 2]: AUC range 0.500–0.500 (should be ~0.5 by construction)
- real_vs_tri, k in [1, 2, 3]: AUC range 0.500–0.500 (should be ~0.5 by construction)
- real_vs_tetra, k in [1, 2, 3, 4]: AUC range 0.500–0.500 (should be ~0.5 by construction)

## Test ROC-AUC

| task | model | length | k=1 | k=2 | k=3 | k=4 | k=5 | k=6 |
|---|---|---|---|---|---|---|---|---|
| real_vs_di | LR | 100 | 0.500 | 0.500 | 0.868 | 0.923 | 0.943 | 0.949 |
| real_vs_di | LR | 200 | 0.500 | 0.500 | 0.944 | 0.977 | 0.985 | 0.986 |
| real_vs_mono | LR | 100 | 0.500 | 0.864 | 0.950 | 0.970 | 0.976 | 0.977 |
| real_vs_mono | LR | 200 | 0.500 | 0.944 | 0.989 | 0.995 | 0.996 | 0.990 |
| real_vs_tetra | LR | 100 | 0.500 | 0.500 | 0.500 | 0.500 | 0.646 | 0.716 |
| real_vs_tetra | LR | 200 | 0.500 | 0.500 | 0.500 | 0.500 | 0.771 | 0.856 |
| real_vs_tri | LR | 100 | 0.500 | 0.500 | 0.500 | 0.768 | 0.842 | 0.873 |
| real_vs_tri | LR | 200 | 0.500 | 0.500 | 0.500 | 0.869 | 0.935 | 0.954 |

Figures: `auc_vs_k.png`, `pca_L*_k*.png`.
