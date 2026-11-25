# Experiment 3 — Step 03: 1D CNN vs k-mer LR

Fit: 70 training genomes; early stopping on 10 validation genomes; test: Experiment 1's 20 held-out genomes. CI: bootstrap over test genomes.

| length | task | cnn_test_auc | cnn_ci_low | cnn_ci_high | best_val_auc | epochs_run | kmer_lr_k6_test_auc | minutes |
|---|---|---|---|---|---|---|---|---|
| 200 | real_vs_tri | 0.964 | 0.961 | 0.966 | 0.968 | 30 | 0.935 | 0.958 |
| 200 | real_vs_tetra | 0.934 | 0.932 | 0.937 | 0.938 | 30 | 0.826 | 0.916 |
| 200 | real_vs_penta | 0.913 | 0.908 | 0.918 | 0.913 | 30 | 0.608 | 0.917 |
| 500 | real_vs_tri | 0.990 | 0.988 | 0.991 | 0.990 | 30 | 0.983 | 0.860 |
| 500 | real_vs_tetra | 0.975 | 0.972 | 0.979 | 0.978 | 30 | 0.943 | 0.857 |
| 500 | real_vs_penta | 0.971 | 0.967 | 0.974 | 0.973 | 30 | 0.770 | 0.865 |

Figure: `cnn_vs_kmer.png`.
