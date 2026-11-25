# Experiment 2 — Step 02: Project detection test

Repeats per scheme: 5. Model: StandardScaler + LogisticRegression (liblinear, default C), equal weight per genome, genome score = mean window score.

## Summary (genome-level ROC-AUC)

| test | representation | n | mean | sd | min | max |
|---|---|---|---|---|---|---|
| A1_NHP_PRJNA624897_vs_otherNHP | 6-mer | 5 | 0.859 | 0.045 | 0.808 | 0.917 |
| A1_NHP_PRJNA624897_vs_otherNHP | composition | 5 | 0.586 | 0.044 | 0.523 | 0.644 |
| A2_NHP_PRJNA607650_vs_otherNHP | 6-mer | 5 | 0.978 | 0.007 | 0.975 | 0.990 |
| A2_NHP_PRJNA607650_vs_otherNHP | composition | 5 | 1.000 | 0.000 | 1.000 | 1.000 |
| A3_HP_PRJNA836696_vs_otherHP | 6-mer | 5 | 0.239 | 0.046 | 0.183 | 0.291 |
| A3_HP_PRJNA836696_vs_otherHP | composition | 5 | 0.793 | 0.026 | 0.766 | 0.829 |
| B0_exp1_random_folds | 6-mer | 1 | 0.787 | nan | 0.787 | 0.787 |
| B0_exp1_random_folds | composition | 1 | 0.556 | nan | 0.556 | 0.556 |
| B1_leave_project_out | 6-mer | 5 | 0.722 | 0.011 | 0.711 | 0.741 |
| B1_leave_project_out | composition | 5 | 0.316 | 0.058 | 0.274 | 0.418 |

## How to read this

- **Part A** tests are label-free (one class only). AUC well above 0.5 means the features carry a project/batch fingerprint.
- **B0** reproduces Experiment 1's folds. **B1** holds out whole BioProjects. The drop from B0 to B1 is the part of the Experiment 1 result that depended on seeing other genomes from the same project.
- B1 folds are uneven (PRJNA624897 lands in one fold). See `partB_fold_composition.csv`.
