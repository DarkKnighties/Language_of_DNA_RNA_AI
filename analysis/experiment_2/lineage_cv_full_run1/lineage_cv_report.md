# Experiment 2 — Step 04: Lineage-grouped CV

Seeds: [42, 43, 44]. 6-mer LR, 80 training genomes.

## Summary (genome-level ROC-AUC)

| test | n | mean | sd | min | max |
|---|---|---|---|---|---|
| G0_project | 3 | 0.718 | 0.007 | 0.711 | 0.724 |
| G1_cluster99 | 3 | 0.641 | 0.037 | 0.599 | 0.663 |
| G2_phylogroup | 3 | 0.721 | 0.013 | 0.708 | 0.734 |
| G3_project_or_cluster | 3 | 0.266 | 0.001 | 0.264 | 0.267 |
| G4_phylogroup_purge_project | 3 | 0.486 | 0.005 | 0.482 | 0.492 |
| G5_project_purge_cluster99 | 3 | 0.376 | 0.064 | 0.321 | 0.446 |
| G0_project [per-fold] | 3 | 0.768 | 0.019 | 0.749 | 0.786 |
| G1_cluster99 [per-fold] | 3 | 0.682 | 0.041 | 0.646 | 0.727 |
| G2_phylogroup [per-fold] | 3 | 0.786 | 0.031 | 0.756 | 0.818 |
| G3_project_or_cluster [per-fold] | 3 | 0.543 | 0.101 | 0.435 | 0.635 |
| G4_phylogroup_purge_project [per-fold] | 3 | 0.435 | 0.032 | 0.406 | 0.470 |
| G5_project_purge_cluster99 [per-fold] | 3 | 0.459 | 0.052 | 0.406 | 0.510 |
| W_A | 3 | 0.497 | 0.025 | 0.470 | 0.520 |
| W_B2 | 3 | 0.720 | 0.022 | 0.705 | 0.744 |

- G0 should match step 02 B1 (~0.72).
- G3 (project-or-cluster components) is unusable if one component holds most genomes.
- G4/G5 are purged splits: validation by one grouping, and training genomes that share
  the other grouping with any validation genome are removed. Strictest usable test.
- `[per-fold]` rows average AUC inside each fold; pooled AUC can be distorted when folds
  differ a lot in size and class balance (each fold has its own model).
- W_* tests use one phylogroup only, grouped by project.
