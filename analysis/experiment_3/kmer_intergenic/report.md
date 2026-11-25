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
| real_vs_di | LR | 100 | 0.500 | 0.500 | 0.746 | 0.832 | 0.856 | 0.878 |
| real_vs_di | LR | 200 | 0.500 | 0.500 | 0.820 | 0.897 | 0.926 | 0.942 |
| real_vs_mono | LR | 100 | 0.500 | 0.795 | 0.857 | 0.899 | 0.910 | 0.921 |
| real_vs_mono | LR | 200 | 0.500 | 0.866 | 0.926 | 0.952 | 0.962 | 0.968 |
| real_vs_tetra | LR | 100 | 0.500 | 0.500 | 0.500 | 0.500 | 0.595 | 0.680 |
| real_vs_tetra | LR | 200 | 0.500 | 0.500 | 0.500 | 0.500 | 0.677 | 0.778 |
| real_vs_tri | LR | 100 | 0.500 | 0.500 | 0.500 | 0.724 | 0.770 | 0.808 |
| real_vs_tri | LR | 200 | 0.500 | 0.500 | 0.500 | 0.801 | 0.852 | 0.891 |

Figures: `auc_vs_k.png`, `pca_L*_k*.png`.
