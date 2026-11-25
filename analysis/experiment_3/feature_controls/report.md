# Experiment 3 — Step 04: feature controls vs CNN

H1 longer / strand-specific words: strand k-mer LR, k = 6, 7, 8.
H2 reading-frame periodicity: frame features (n-mers n<=4 by codon phase, sorted).

## Test ROC-AUC

| length | task | canonical 6-mer | strand 6-mer | strand 7-mer | strand 8-mer | frame n<=4 | frame + strand 8-mer | CNN |
|---|---|---|---|---|---|---|---|---|
| 200 | real_vs_penta | 0.608 | 0.604 | 0.621 | 0.628 | 0.882 | 0.860 | 0.913 |
| 200 | real_vs_tetra | 0.826 | 0.821 | 0.809 | 0.822 | 0.894 | 0.918 | 0.934 |
| 200 | real_vs_tri | 0.935 | 0.932 | 0.924 | 0.930 | 0.947 | 0.965 | 0.964 |
| 500 | real_vs_penta | 0.770 | 0.760 | 0.771 | 0.826 | 0.947 | 0.964 | 0.971 |
| 500 | real_vs_tetra | 0.943 | 0.933 | 0.944 | 0.956 | 0.950 | 0.985 | 0.975 |
| 500 | real_vs_tri | 0.983 | 0.985 | 0.989 | 0.990 | 0.989 | 0.996 | 0.990 |

Figure: `controls_vs_cnn.png`.
