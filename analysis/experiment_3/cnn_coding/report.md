# Experiment 3 — Step 03: 1D CNN vs k-mer LR

Fit: 70 training genomes; early stopping on 10 validation genomes; test: Experiment 1's 20 held-out genomes. CI: bootstrap over test genomes.

| length | task | cnn_test_auc | cnn_ci_low | cnn_ci_high | best_val_auc | epochs_run | kmer_lr_k6_test_auc | minutes |
|---|---|---|---|---|---|---|---|---|
| 100 | real_vs_tri | 0.936 | 0.932 | 0.939 | 0.938 | 30 | 0.873 | 0.665 |
| 100 | real_vs_tetra | 0.907 | 0.901 | 0.915 | 0.899 | 30 | 0.716 | 0.647 |
| 200 | real_vs_tri | 0.979 | 0.976 | 0.982 | 0.982 | 30 | 0.954 | 0.586 |
| 200 | real_vs_tetra | 0.965 | 0.961 | 0.968 | 0.966 | 30 | 0.856 | 0.577 |

Figure: `cnn_vs_kmer.png`.
