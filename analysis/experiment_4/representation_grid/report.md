# Experiment 4 - Step 05: representation x model grid

## HP vs NHP (genome-level ROC-AUC)

S1-S3: cross-validation on the 80 training genomes; S4: 20 held-out test genomes. S3 holds out lab and lineage together (Experiment 2's decisive test).

| representation | model | S1 random genome folds | S2 projects held out | S3 lab + lineage held out | S4 held-out test genomes |
|---|---|---|---|---|---|
| bow_k3 | LR | 0.539 | 0.529 | 0.527 | 0.270 |
| bow_k3 | MLP | 0.517 | 0.738 | 0.421 | 0.240 |
| bow_k3 | RF | 0.557 | 0.536 | 0.506 | 0.330 |
| bow_k3 | Tree | 0.536 | 0.613 | 0.412 | 0.560 |
| bow_k6 | LR | 0.708 | 0.627 | 0.631 | 0.460 |
| bow_k6 | MLP | 0.592 | 0.496 | 0.539 | 0.520 |
| bow_k6 | RF | 0.554 | 0.474 | 0.505 | 0.670 |
| bow_k6 | Tree | 0.520 | 0.495 | 0.398 | 0.520 |
| noise_k0 | LR | 0.618 | 0.663 | 0.527 | 0.500 |
| noise_k0 | MLP | 0.618 | 0.719 | 0.459 | 0.310 |
| noise_k0 | RF | 0.609 | 0.736 | 0.555 | 0.400 |
| noise_k0 | Tree | 0.544 | 0.507 | 0.514 | 0.580 |
| tfidf_k3 | LR | 0.542 | 0.515 | 0.537 | 0.260 |
| tfidf_k3 | MLP | 0.502 | 0.634 | 0.495 | 0.250 |
| tfidf_k3 | RF | 0.609 | 0.538 | 0.508 | 0.300 |
| tfidf_k3 | Tree | 0.546 | 0.605 | 0.583 | 0.480 |
| tfidf_k6 | LR | 0.706 | 0.626 | 0.627 | 0.440 |
| tfidf_k6 | MLP | 0.564 | 0.562 | 0.571 | 0.480 |
| tfidf_k6 | RF | 0.589 | 0.396 | 0.484 | 0.690 |
| tfidf_k6 | Tree | 0.604 | 0.633 | 0.649 | 0.440 |
| tfidf_k8 | LR | 0.487 | 0.436 | 0.561 | 0.500 |
| tfidf_k8 | MLP | 0.512 | 0.548 | 0.460 | 0.530 |
| tfidf_k8 | Tree | 0.627 | 0.554 | 0.434 | 0.450 |
| w2v_k3 | LR | 0.649 | 0.614 | 0.546 | 0.390 |
| w2v_k3 | MLP | 0.624 | 0.747 | 0.509 | 0.450 |
| w2v_k3 | RF | 0.630 | 0.579 | 0.438 | 0.590 |
| w2v_k3 | Tree | 0.555 | 0.569 | 0.595 | 0.800 |
| w2v_k4 | LR | 0.669 | 0.628 | 0.547 | 0.420 |
| w2v_k4 | MLP | 0.592 | 0.421 | 0.432 | 0.630 |
| w2v_k4 | RF | 0.493 | 0.477 | 0.437 | 0.460 |
| w2v_k4 | Tree | 0.515 | 0.499 | 0.551 | 0.590 |
| w2v_k6 | LR | 0.531 | 0.509 | 0.483 | 0.390 |
| w2v_k6 | MLP | 0.546 | 0.425 | 0.489 | 0.390 |
| w2v_k6 | RF | 0.512 | 0.534 | 0.382 | 0.480 |
| w2v_k6 | Tree | 0.463 | 0.413 | 0.506 | 0.420 |
| w2v_tfidf_k6 | LR | 0.530 | 0.512 | 0.499 | 0.410 |
| w2v_tfidf_k6 | MLP | 0.549 | 0.592 | 0.549 | 0.390 |
| w2v_tfidf_k6 | RF | 0.503 | 0.469 | 0.438 | 0.390 |
| w2v_tfidf_k6 | Tree | 0.444 | 0.536 | 0.542 | 0.400 |

Best per scheme:

| scheme | representation | model | auc |
|---|---|---|---|
| S4 held-out test genomes | w2v_k3 | Tree | 0.800 |
| S2 projects held out | w2v_k3 | MLP | 0.747 |
| S1 random genome folds | bow_k6 | LR | 0.708 |
| S3 lab + lineage held out | tfidf_k6 | Tree | 0.649 |

### What pure noise scores in each scheme

200 repetitions of 30 random features per window, same folds, balancing and genome scoring (logistic regression). With one class per project, a single noise draw can land far from 0.5, so a cell is only evidence if it beats the noise 95th percentile - and about 5% of cells will by chance.

| scheme | noise_mean | noise_95pct | noise_99pct | cells | cells_above_95pct | expected_by_chance |
|---|---|---|---|---|---|---|
| S1 random genome folds | 0.501 | 0.648 | 0.672 | 39 | 4 | 1.950 |
| S2 projects held out | 0.502 | 0.632 | 0.678 | 39 | 7 | 1.950 |
| S3 lab + lineage held out | 0.506 | 0.633 | 0.692 | 39 | 1 | 1.950 |
| S4 held-out test genomes | 0.487 | 0.710 | 0.760 | 39 | 1 | 1.950 |

Cells above the noise 95th percentile:

| scheme | representation | model | auc | noise_95pct |
|---|---|---|---|---|
| S2 projects held out | noise_k0 | LR | 0.663 | 0.632 |
| S2 projects held out | noise_k0 | RF | 0.736 | 0.632 |
| S2 projects held out | noise_k0 | MLP | 0.719 | 0.632 |
| S2 projects held out | bow_k3 | MLP | 0.738 | 0.632 |
| S2 projects held out | tfidf_k3 | MLP | 0.634 | 0.632 |
| S1 random genome folds | bow_k6 | LR | 0.708 | 0.648 |
| S1 random genome folds | tfidf_k6 | LR | 0.706 | 0.648 |
| S2 projects held out | tfidf_k6 | Tree | 0.633 | 0.632 |
| S3 lab + lineage held out | tfidf_k6 | Tree | 0.649 | 0.633 |
| S1 random genome folds | w2v_k3 | LR | 0.649 | 0.648 |
| S4 held-out test genomes | w2v_k3 | Tree | 0.800 | 0.710 |
| S2 projects held out | w2v_k3 | MLP | 0.747 | 0.632 |
| S1 random genome folds | w2v_k4 | LR | 0.669 | 0.648 |

## Real vs shuffled (test ROC-AUC, 20 held-out genomes)

| representation | model | real_vs_penta | real_vs_tetra |
|---|---|---|---|
| bow_k3 | LR | 0.500 | 0.500 |
| bow_k3 | MLP | 0.500 | 0.500 |
| bow_k3 | RF | 0.500 | 0.500 |
| bow_k3 | Tree | 0.500 | 0.500 |
| bow_k6 | LR | 0.597 | 0.822 |
| bow_k6 | MLP | 0.579 | 0.844 |
| bow_k6 | RF | 0.624 | 0.824 |
| bow_k6 | Tree | 0.552 | 0.643 |
| tfidf_k3 | LR | 0.500 | 0.500 |
| tfidf_k3 | MLP | 0.500 | 0.500 |
| tfidf_k3 | RF | 0.500 | 0.500 |
| tfidf_k3 | Tree | 0.500 | 0.500 |
| tfidf_k6 | LR | 0.598 | 0.824 |
| tfidf_k6 | MLP | 0.577 | 0.839 |
| tfidf_k6 | RF | 0.605 | 0.799 |
| tfidf_k6 | Tree | 0.551 | 0.640 |
| tfidf_k8 | LR | 0.635 | 0.825 |
| tfidf_k8 | MLP | 0.679 | 0.858 |
| tfidf_k8 | Tree | 0.522 | 0.555 |
| w2v_k3 | LR | 0.500 | 0.500 |
| w2v_k3 | MLP | 0.500 | 0.500 |
| w2v_k3 | RF | 0.500 | 0.500 |
| w2v_k3 | Tree | 0.500 | 0.500 |
| w2v_k4 | LR | 0.500 | 0.500 |
| w2v_k4 | MLP | 0.500 | 0.500 |
| w2v_k4 | RF | 0.500 | 0.500 |
| w2v_k4 | Tree | 0.500 | 0.500 |
| w2v_k6 | LR | 0.516 | 0.637 |
| w2v_k6 | MLP | 0.512 | 0.656 |
| w2v_k6 | RF | 0.518 | 0.634 |
| w2v_k6 | Tree | 0.504 | 0.566 |
| w2v_tfidf_k6 | LR | 0.516 | 0.635 |
| w2v_tfidf_k6 | MLP | 0.513 | 0.654 |
| w2v_tfidf_k6 | RF | 0.517 | 0.634 |
| w2v_tfidf_k6 | Tree | 0.505 | 0.560 |

References:

| task | model | auc |
|---|---|---|
| real_vs_tri | CNN (Exp 3) | 0.964 |
| real_vs_tetra | CNN (Exp 3) | 0.934 |
| real_vs_penta | CNN (Exp 3) | 0.913 |
| real_vs_tri | transformer nt | 0.502 |
| real_vs_tri | transformer kmer | 0.940 |
| real_vs_tetra | transformer nt | 0.497 |
| real_vs_tetra | transformer kmer | 0.836 |
| real_vs_penta | transformer nt | 0.492 |
| real_vs_penta | transformer kmer | 0.603 |

Figures: `disease_grid.png`, `shuffle_grid.png`.
