# Experiment 4 - Step 04: transformer vs CNN

Same splits, augmentation and early-stopping protocol as the Experiment 3 CNN.

| model | length | task | test_auc | ci_low | ci_high | best_val_auc | epochs_run | params | minutes |
|---|---|---|---|---|---|---|---|---|---|
| transformer_nt | 200 | real_vs_tetra | 0.504 | 0.500 | 0.510 | 0.497 | 6.000 | 147201.000 | 1.907 |
| transformer_kmer | 200 | real_vs_tetra | 0.836 | 0.828 | 0.843 | 0.845 | 9.000 | 408769.000 | 2.740 |
| transformer_conv | 200 | real_vs_tetra | 0.833 | 0.828 | 0.837 | 0.845 | 30.000 | 149569.000 | 9.113 |
| transformer_nt | 200 | real_vs_penta | 0.512 | 0.502 | 0.524 | 0.509 | 14.000 | 147201.000 | 4.218 |
| transformer_kmer | 200 | real_vs_penta | 0.599 | 0.590 | 0.608 | 0.610 | 12.000 | 408769.000 | 3.643 |
| transformer_conv | 200 | real_vs_penta | 0.623 | 0.615 | 0.632 | 0.629 | 22.000 | 149569.000 | 6.699 |
| CNN (Exp 3) | 200 | real_vs_tetra | 0.934 | 0.932 | 0.937 |  |  |  |  |
| 6-mer LR (Exp 3) | 200 | real_vs_tetra | 0.826 |  |  |  |  |  |  |
| CNN (Exp 3) | 200 | real_vs_penta | 0.913 | 0.908 | 0.918 |  |  |  |  |
| 6-mer LR (Exp 3) | 200 | real_vs_penta | 0.608 |  |  |  |  |  |  |

Figure: `transformer_vs_cnn.png`.
