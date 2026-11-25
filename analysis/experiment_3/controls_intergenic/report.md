# Experiment 3 — Step 04: feature controls vs CNN

H1 longer / strand-specific words: strand k-mer LR, k = 6, 7, 8.
H2 reading-frame periodicity: frame features (n-mers n<=4 by codon phase, sorted).

## Test ROC-AUC

| length | task | canonical 6-mer | strand 6-mer | strand 7-mer | strand 8-mer | frame n<=4 | CNN |
|---|---|---|---|---|---|---|---|
| 100 | real_vs_tetra | 0.680 | 0.669 | 0.709 | 0.774 | 0.530 | 0.813 |
| 100 | real_vs_tri | 0.808 | 0.800 | 0.809 | 0.847 | 0.721 | 0.866 |
| 200 | real_vs_tetra | 0.778 | 0.769 | 0.815 | 0.892 | 0.562 | 0.905 |
| 200 | real_vs_tri | 0.891 | 0.883 | 0.895 | 0.934 | 0.803 | 0.932 |

Figure: `controls_vs_cnn.png`.
