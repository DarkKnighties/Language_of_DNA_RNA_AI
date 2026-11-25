# Experiment 3 — Step 03: 1D CNN vs k-mer LR

Fit: 70 training genomes; early stopping on 10 validation genomes; test: Experiment 1's 20 held-out genomes. CI: bootstrap over test genomes.

| length | task | cnn_test_auc | cnn_ci_low | cnn_ci_high | best_val_auc | epochs_run | kmer_lr_k6_test_auc | minutes |
|---|---|---|---|---|---|---|---|---|
| 200 | real_vs_tri | 0.953 | 0.951 | 0.955 | 0.958 | 15 | 0.935 | 0.470 |
| 200 | real_vs_tetra | 0.923 | 0.920 | 0.926 | 0.925 | 15 | 0.826 | 0.451 |
| 200 | real_vs_penta | 0.904 | 0.899 | 0.909 | 0.905 | 15 | 0.608 | 0.480 |
| 500 | real_vs_tri | 0.984 | 0.982 | 0.986 | 0.985 | 15 | 0.983 | 0.444 |
| 500 | real_vs_tetra | 0.964 | 0.959 | 0.968 | 0.964 | 15 | 0.943 | 0.437 |
| 500 | real_vs_penta | 0.962 | 0.958 | 0.965 | 0.963 | 15 | 0.770 | 0.442 |

Figure: `cnn_vs_kmer.png`.
