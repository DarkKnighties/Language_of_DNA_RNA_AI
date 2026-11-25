# Experiment 4 - Step 02: statistics of the DNA language

Training genomes: 80 (40 HP, 40 NHP); both strands counted.

## A. Vocabulary and sparsity

Share of the canonical vocabulary seen at least once, by document length (mean over windows):

| k | possible_words | canonical_words | observed_in_200bp | observed_in_1000bp | observed_in_10000bp | observed_in_100000bp | observed_in_genome | mean_count_per_word_genome |
|---|---|---|---|---|---|---|---|---|
| 1.000 | 4.000 | 2.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 2548385.000 |
| 2.000 | 16.000 | 10.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 509676.600 |
| 3.000 | 64.000 | 32.000 | 0.987 | 1.000 | 1.000 | 1.000 | 1.000 | 159273.812 |
| 4.000 | 256.000 | 136.000 | 0.704 | 0.978 | 0.998 | 1.000 | 1.000 | 37476.162 |
| 5.000 | 1024.000 | 512.000 | 0.298 | 0.776 | 0.995 | 1.000 | 1.000 | 9954.598 |
| 6.000 | 4096.000 | 2080.000 | 0.087 | 0.349 | 0.930 | 0.998 | 1.000 | 2450.361 |
| 7.000 | 16384.000 | 8192.000 | 0.023 | 0.110 | 0.614 | 0.982 | 1.000 | 622.161 |
| 8.000 | 65536.000 | 32896.000 | 0.006 | 0.029 | 0.241 | 0.833 | 1.000 | 154.935 |

## C. Predictability of the next letter (bits; 2 = random)

| k | context_letters | h_k_genome_median | h_k_HP_median | h_k_NHP_median | HP_vs_NHP_p | states_per_genome_count |
|---|---|---|---|---|---|---|
| 1.000 | 0.000 | 2.000 | 2.000 | 2.000 | 0.015 | 2548385.000 |
| 2.000 | 1.000 | 1.982 | 1.982 | 1.982 | 0.105 | 637095.750 |
| 3.000 | 2.000 | 1.964 | 1.964 | 1.964 | 0.202 | 159273.812 |
| 4.000 | 3.000 | 1.952 | 1.952 | 1.952 | 0.053 | 39818.422 |
| 5.000 | 4.000 | 1.945 | 1.945 | 1.944 | 0.044 | 9954.598 |
| 6.000 | 5.000 | 1.938 | 1.938 | 1.938 | 0.088 | 2488.647 |
| 7.000 | 6.000 | 1.933 | 1.933 | 1.933 | 0.213 | 622.161 |
| 8.000 | 7.000 | 1.927 | 1.927 | 1.927 | 0.358 | 155.540 |

When `states_per_genome_count` drops toward ~10, the entropy estimate starts to be biased low by finite counts; read the last k with care.

## D. Common, rare and surprising words

See `top_words.md` and `words_k*.csv`.

## E. Disease words

Significant words (Mann-Whitney p < 0.001) with the real labels vs labels reassigned to whole BioProjects at random (same number of HP projects). If the real count is not above the null, the 'disease words' are no more than what lab structure alone produces.

| k | words_tested | significant_real | significant_null_median | significant_null_95pct | share_of_null_at_or_above_real | exclusive_real | exclusive_null_median |
|---|---|---|---|---|---|---|---|
| 6.00 | 2080.00 | 41.00 | 2.00 | 71.25 | 0.13 | 0.00 | 0.00 |
| 8.00 | 32896.00 | 366.00 | 62.50 | 1839.00 | 0.26 | 0.00 | 0.00 |

Projects containing both classes among the training genomes: 0.

Top words by p-value (within-class project R2 near 1 = projects of the same class disagree, i.e. the word behaves like a lab marker; median over all tested words: k=6: 0.65, k=8: 0.62):

| k | word | log2_HP_over_NHP | p_mannwhitney | within_class_project_R2 | known_element |
|---|---|---|---|---|---|
| 6 | AGGAAG | 0.0164 | 7.16e-06 | 0.672 |  |
| 6 | AACTAC | -0.025 | 4.6e-05 | 0.498 |  |
| 6 | CATCAA | -0.0126 | 0.000121 | 0.697 |  |
| 6 | CGGAGC | 0.0291 | 0.000126 | 0.634 |  |
| 6 | CTACTA | -0.0437 | 0.000136 | 0.538 |  |
| 6 | AACAAT | -0.0212 | 0.000159 | 0.604 |  |
| 6 | AGAGCT | 0.031 | 0.000178 | 0.689 |  |
| 6 | ATATTG | -0.0142 | 0.000233 | 0.411 |  |
| 6 | CAATAA | -0.0185 | 0.000233 | 0.563 |  |
| 6 | ATCAAC | -0.02 | 0.000242 | 0.665 |  |
| 8 | GGCTCAGA | 0.159 | 1.38e-07 | 0.735 |  |
| 8 | AGTCACTA | -0.164 | 1.45e-07 | 0.653 |  |
| 8 | GCGCCGTA | -0.0571 | 2.59e-06 | 0.579 |  |
| 8 | AGGTAGAC | -0.117 | 3.44e-06 | 0.56 |  |
| 8 | CTCCCTCA | 0.165 | 4.14e-06 | 0.605 |  |
| 8 | ACTTCCCA | -0.0931 | 4.54e-06 | 0.619 |  |
| 8 | ACATATCG | -0.0591 | 6.54e-06 | 0.744 |  |
| 8 | ACTACATG | -0.0967 | 8.57e-06 | 0.729 |  |
| 8 | GTCATACA | 0.114 | 8.57e-06 | 0.804 |  |
| 8 | GAACAGCC | 0.084 | 1.07e-05 | 0.596 |  |

## F. Class statistics

| statistic | HP_median | NHP_median | p_mannwhitney |
|---|---|---|---|
| acgt_bases | 5.13e+06 | 5.067e+06 | 0.1248 |
| gc | 0.5069 | 0.5062 | 0.01511 |
| distinct_8mers | 3.288e+04 | 3.288e+04 | 0.4099 |

Figures: `sparsity_vs_k.png`, `zipf.png`, `entropy.png`, `volcano_k6.png`.
