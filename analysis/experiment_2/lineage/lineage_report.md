# Experiment 2 — Step 03: Lineage audit

Mash k=21, sketch 10000. Average-linkage cut-offs: {'clu_995': 0.005, 'clu_99': 0.01, 'clu_98': 0.02, 'clu_97': 0.03}.

## Phylogroup vs label

| phylogroup | HP | NHP | total |
|---|---|---|---|
| B2 | 11 | 18 | 29 |
| A | 14 | 14 | 28 |
| B1 | 9 | 5 | 14 |
| D | 4 | 6 | 10 |
| C | 6 | 0 | 6 |
| E | 4 | 0 | 4 |
| F | 1 | 3 | 4 |
| U | 0 | 2 | 2 |
| EC_control_fail | 0 | 1 | 1 |
| G | 0 | 1 | 1 |
| cryptic | 1 | 0 | 1 |

## Association with label

| field | n_levels | singleton_levels | mixed_levels | genomes_in_mixed_levels | genomes_in_pure_levels_2plus | cramers_v | permutation_p |
|---|---|---|---|---|---|---|---|
| phylogroup | 11 | 3 | 5 | 85 | 12 | 0.439 | 0.015 |
| mlst_st | 56 | 40 | 5 | 25 | 28 | 0.862 | 0.000 |
| clu_995 | 71 | 56 | 5 | 16 | 28 | 0.936 | 0.001 |
| clu_99 | 45 | 27 | 8 | 40 | 33 | 0.804 | 0.000 |
| clu_98 | 7 | 2 | 4 | 94 | 4 | 0.329 | 0.058 |
| clu_97 | 3 | 1 | 2 | 99 | 0 | 0.196 | 0.125 |

## Phylogroup by project

| phylogroup | PRJNA413669 | PRJNA421191 | PRJNA566431 | PRJNA599529 | PRJNA607650 | PRJNA624897 | PRJNA650131 | PRJNA836696 | other |
|---|---|---|---|---|---|---|---|---|---|
| A | 0 | 2 | 1 | 2 | 6 | 2 | 3 | 2 | 10 |
| B1 | 0 | 0 | 0 | 0 | 1 | 2 | 0 | 0 | 11 |
| B2 | 1 | 0 | 0 | 0 | 0 | 12 | 0 | 1 | 15 |
| C | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 5 |
| D | 1 | 0 | 0 | 0 | 0 | 6 | 0 | 1 | 2 |
| E | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 |
| EC_control_fail | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| F | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 2 |
| G | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 |
| U | 0 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 0 |
| cryptic | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |

## Similarity-only kNN baseline (leave-one-out)

| genomes | same_project_neighbours | k | roc_auc | accuracy_at_0.5 |
|---|---|---|---|---|
| all_100 | allowed | 1 | 0.670 | 0.670 |
| all_100 | allowed | 3 | 0.796 | 0.770 |
| all_100 | allowed | 5 | 0.741 | 0.670 |
| all_100 | excluded | 1 | 0.560 | 0.560 |
| all_100 | excluded | 3 | 0.619 | 0.640 |
| all_100 | excluded | 5 | 0.542 | 0.530 |
| train_80 | allowed | 1 | 0.638 | 0.637 |
| train_80 | allowed | 3 | 0.668 | 0.613 |
| train_80 | allowed | 5 | 0.641 | 0.588 |
| train_80 | excluded | 1 | 0.537 | 0.537 |
| train_80 | excluded | 3 | 0.543 | 0.537 |
| train_80 | excluded | 5 | 0.459 | 0.475 |

Compare `train_80`, same-project excluded, against step 02 B1 (6-mer, leave-project-out, 0.722).
