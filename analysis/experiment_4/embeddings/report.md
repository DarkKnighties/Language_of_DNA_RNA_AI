# Experiment 4 - Step 03: word2vec embeddings of DNA words

Training genomes only. Skip-gram, window 5, 5 epochs, fixed in advance.

## T1-T2: codons (AUC 0.5 = no relation between cosine and the property)

| corpus | vectors | mean_cos_synonymous | mean_cos_other | T1_auc_synonymous | T1_p | T1_auc_same_first_two_letters | T1_nn_hit_rate | T1_nn_chance | T2_auc_same_aa_class |
|---|---|---|---|---|---|---|---|---|---|
| codon text | centred | 0.175 | -0.0244 | 0.723 | 1.06e-12 | 0.635 | 0.441 | 0.0492 | 0.558 |
| control: shuffled within gene | centred | 0.149 | -0.0171 | 0.621 | 7.17e-05 | 0.447 | 0.203 | 0.0492 | 0.568 |
| control: shuffled across genes | centred | -0.0377 | -0.0145 | 0.464 | 0.87 | 0.571 | 0.0169 | 0.0492 | 0.479 |
| genome text k=3 | centred | 0.217 | -0.028 | 0.786 | 1.1e-19 | 0.376 | 0.339 | 0.0492 | 0.547 |
| codon text | raw | 0.93 | 0.92 | 0.62 | 7.42e-05 | 0.59 | 0.407 | 0.0492 | 0.539 |
| control: shuffled within gene | raw | 0.984 | 0.983 | 0.58 | 0.00607 | 0.524 | 0.203 | 0.0492 | 0.579 |
| control: shuffled across genes | raw | 0.998 | 0.998 | 0.426 | 0.99 | 0.519 | 0.0508 | 0.0492 | 0.535 |
| genome text k=3 | raw | 0.961 | 0.951 | 0.696 | 3.26e-10 | 0.392 | 0.271 | 0.0492 | 0.549 |

`T1_auc_same_first_two_letters` compares synonymous and non-synonymous codons that share their first two letters, so shared spelling cannot explain the difference.

## T3: reverse complements

| corpus | T3_mean_cos_revcomp | T3_mean_cos_random | T3_auc_revcomp |
|---|---|---|---|
| genome text k=3 | -0.018 | -0.000 | 0.485 |
| genome text k=4 | -0.022 | 0.002 | 0.472 |
| genome text k=6 | 0.036 | 0.001 | 0.547 |

## T4: cosine by Hamming distance

| hamming | 3 | 4 | 6 |
|---|---|---|---|
| 1.000 | 0.305 | 0.367 | 0.379 |
| 2.000 | 0.019 | 0.118 | 0.213 |
| 3.000 | -0.157 | -0.024 | 0.101 |
| 4.000 |  | -0.113 | 0.022 |
| 5.000 |  |  | -0.038 |
| 6.000 |  |  | -0.086 |

Nearest neighbours: `neighbours.md`. Figures: `codon_space.png`, `synonymous_similarity.png`.
