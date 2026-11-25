# Experiment 4 - Step 04: transformer vs CNN

Same splits, augmentation and early-stopping protocol as the Experiment 3 CNN.

| model | length | task | test_auc | ci_low | ci_high | best_val_auc | epochs_run | params | minutes |
|---|---|---|---|---|---|---|---|---|---|
| transformer_nt | 200 | real_vs_tri | 0.502 | 0.497 | 0.507 | 0.507 | 6.000 | 147201.000 | 1.942 |
| transformer_kmer | 200 | real_vs_tri | 0.940 | 0.935 | 0.944 | 0.948 | 15.000 | 408769.000 | 4.674 |
| transformer_nt | 200 | real_vs_tetra | 0.497 | 0.494 | 0.499 | 0.503 | 8.000 | 147201.000 | 2.491 |
| transformer_kmer | 200 | real_vs_tetra | 0.836 | 0.828 | 0.843 | 0.845 | 18.000 | 408769.000 | 5.518 |
| transformer_nt | 200 | real_vs_penta | 0.492 | 0.485 | 0.499 | 0.509 | 19.000 | 147201.000 | 5.776 |
| transformer_kmer | 200 | real_vs_penta | 0.603 | 0.595 | 0.609 | 0.613 | 25.000 | 408769.000 | 7.619 |
| CNN (Exp 3) | 200 | real_vs_tri | 0.964 | 0.961 | 0.966 |  |  |  |  |
| 6-mer LR (Exp 3) | 200 | real_vs_tri | 0.935 |  |  |  |  |  |  |
| CNN (Exp 3) | 200 | real_vs_tetra | 0.934 | 0.932 | 0.937 |  |  |  |  |
| 6-mer LR (Exp 3) | 200 | real_vs_tetra | 0.826 |  |  |  |  |  |  |
| CNN (Exp 3) | 200 | real_vs_penta | 0.913 | 0.908 | 0.918 |  |  |  |  |
| 6-mer LR (Exp 3) | 200 | real_vs_penta | 0.608 |  |  |  |  |  |  |

Figure: `transformer_vs_cnn.png`.
