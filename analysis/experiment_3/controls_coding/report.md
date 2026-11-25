# Experiment 3 — Step 04: feature controls vs CNN

H1 longer / strand-specific words: strand k-mer LR, k = 6, 7, 8.
H2 reading-frame periodicity: frame features (n-mers n<=4 by codon phase, sorted).

## Test ROC-AUC

| length | task | canonical 6-mer | strand 6-mer | strand 7-mer | strand 8-mer | frame n<=4 | CNN |
|---|---|---|---|---|---|---|---|
| 100 | real_vs_tetra | 0.716 | 0.708 | 0.704 | 0.694 | 0.849 | 0.907 |
| 100 | real_vs_tri | 0.873 | 0.868 | 0.849 | 0.846 | 0.903 | 0.936 |
| 200 | real_vs_tetra | 0.856 | 0.845 | 0.831 | 0.851 | 0.965 | 0.965 |
| 200 | real_vs_tri | 0.954 | 0.949 | 0.944 | 0.953 | 0.981 | 0.979 |

Figure: `controls_vs_cnn.png`.
