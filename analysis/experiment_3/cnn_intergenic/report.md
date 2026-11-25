# Experiment 3 — Step 03: 1D CNN vs k-mer LR

Fit: 70 training genomes; early stopping on 10 validation genomes; test: Experiment 1's 20 held-out genomes. CI: bootstrap over test genomes.

| length | task | cnn_test_auc | cnn_ci_low | cnn_ci_high | best_val_auc | epochs_run | kmer_lr_k6_test_auc | minutes |
|---|---|---|---|---|---|---|---|---|
| 100 | real_vs_tri | 0.866 | 0.859 | 0.874 | 0.879 | 30 | 0.808 | 0.644 |
| 100 | real_vs_tetra | 0.813 | 0.802 | 0.820 | 0.822 | 30 | 0.680 | 0.619 |
| 200 | real_vs_tri | 0.932 | 0.925 | 0.939 | 0.937 | 30 | 0.891 | 0.550 |
| 200 | real_vs_tetra | 0.905 | 0.894 | 0.918 | 0.917 | 30 | 0.778 | 0.571 |

Figure: `cnn_vs_kmer.png`.
