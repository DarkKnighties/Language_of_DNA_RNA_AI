# Experiment 2 — Step 04: Lineage-grouped CV

Seeds: [42, 43, 44]. 6-mer LR, 80 training genomes.

## Summary (genome-level ROC-AUC)

| test | n | mean | sd | min | max |
|---|---|---|---|---|---|
| G4_phylogroup_purge_project | 3 | 0.486 | 0.005 | 0.482 | 0.492 |
| G4_phylogroup_purge_project_RANDOM_PURGE | 9 | 0.613 | 0.035 | 0.554 | 0.666 |
| G5_project_purge_cluster99 | 3 | 0.376 | 0.064 | 0.321 | 0.446 |
| G5_project_purge_cluster99_RANDOM_PURGE | 9 | 0.648 | 0.034 | 0.582 | 0.691 |
| G4_phylogroup_purge_project [per-fold] | 3 | 0.435 | 0.032 | 0.406 | 0.470 |
| G4_phylogroup_purge_project_RANDOM_PURGE [per-fold] | 9 | 0.637 | 0.098 | 0.473 | 0.782 |
| G5_project_purge_cluster99 [per-fold] | 3 | 0.459 | 0.052 | 0.406 | 0.510 |
| G5_project_purge_cluster99_RANDOM_PURGE [per-fold] | 9 | 0.686 | 0.046 | 0.613 | 0.759 |

- G0 should match step 02 B1 (~0.72).
- G3 (project-or-cluster components) is unusable if one component holds most genomes.
- G4/G5 are purged splits: validation by one grouping, and training genomes that share
  the other grouping with any validation genome are removed. Strictest usable test.
- `[per-fold]` rows average AUC inside each fold; pooled AUC can be distorted when folds
  differ a lot in size and class balance (each fold has its own model).
- W_* tests use one phylogroup only, grouped by project.
