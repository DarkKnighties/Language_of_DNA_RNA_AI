# Experiment 4 - Step 10: testing the AI explanations

## V1. Do the transformers use position? (Obs 9)

Same test windows scored with and without positional embeddings. Correlation ~1 and equal AUC = the model ignores word order. All models were trained with a one-epoch linear warm-up.

| task | tokens | test_auc | test_auc_without_position | corr_with_without_position | max_abs_change | train_auc | pred_sd_test | token_embedding_norm | position_embedding_norm |
|---|---|---|---|---|---|---|---|---|---|
| real_vs_tetra | nt | 0.5025 | 0.5012 | 0.7239 | 0.002904 | 0.4934 | 0.0009276 | 0.1531 | 0.1614 |
| real_vs_tetra | kmer | 0.8291 | 0.8294 | 0.9638 | 0.5625 | 0.8732 | 0.3061 | 0.2476 | 0.1983 |
| real_vs_tetra | conv | 0.8116 | 0.8281 | 0.9174 | 0.7603 | 0.8826 | 0.3323 | 0.1586 | 0.5177 |
| real_vs_penta | nt | 0.5105 | 0.4954 | 0.06091 | 0.001336 | 0.4953 | 0.0001153 | 0.1549 | 0.1717 |
| real_vs_penta | kmer | 0.5986 | 0.5898 | 0.7786 | 0.4996 | 0.6739 | 0.09698 | 0.2974 | 0.2804 |
| real_vs_penta | conv | 0.6195 | 0.6263 | 0.879 | 0.2175 | 0.649 | 0.09931 | 0.1586 | 0.5451 |

## V2. Shuffles identical to their source window (Obs 2)

An identical 'shuffle' cannot be told apart, so the share caps the possible AUC.

| length | shuffle | windows | identical_to_source | share_identical |
|---|---|---|---|---|
| 200 | mono | 30000 | 0 | 0.0000 |
| 200 | di | 30000 | 0 | 0.0000 |
| 200 | tri | 30000 | 0 | 0.0000 |
| 200 | tetra | 30000 | 0 | 0.0000 |
| 200 | penta | 30000 | 0 | 0.0000 |
| 500 | mono | 15000 | 0 | 0.0000 |
| 500 | di | 15000 | 0 | 0.0000 |
| 500 | tri | 15000 | 0 | 0.0000 |
| 500 | tetra | 15000 | 0 | 0.0000 |
| 500 | penta | 15000 | 0 | 0.0000 |

## V3. Is the gain specific to period 3? (Obs 3)

Period 1 = plain 1-4-mer counts (no position). Periods 3 and 6 contain the codon period.

| period | real_vs_penta | real_vs_tetra |
|---|---|---|
| 1.000 | 0.500 | 0.500 |
| 2.000 | 0.507 | 0.503 |
| 3.000 | 0.879 | 0.891 |
| 4.000 | 0.509 | 0.512 |
| 5.000 | 0.511 | 0.504 |
| 6.000 | 0.824 | 0.835 |

## V4. Why is CTAG avoided? (Obs 8)

20 E. coli genomes, 99,824 predicted genes, 13,400,319 bp intergenic. Register r = the word starts at codon position r+1 (in-frame genes, 5'->3'). For CTAG: register 0 contains the codon CTA, register 2 the stop codon TAG, register 1 neither. Phase-aware expectation knows each register's 3-mer counts, so codon usage cancels. Intergenic: both strands, no frame.

| word | whole_genome_free | intergenic_free | genes_register0_phase_aware | genes_register1_phase_aware | genes_register2_phase_aware |
|---|---|---|---|---|---|
| CTAG | 0.297 | 0.486 | 0.398 | 0.277 | 0.407 |
| GGCC | 0.572 | 0.736 | 0.597 | 0.685 | 0.469 |
| TATA | 0.719 | 0.849 | 0.789 | 0.584 | 0.742 |
| GATC | 0.788 | 0.613 | 0.808 | 0.555 | 0.803 |
| CTAC | 1.357 | 1.387 | 1.394 | 1.065 | 1.128 |
| CTTC | 1.329 | 1.113 | 0.809 | 1.216 | 1.442 |
| CGCC | 1.251 | 1.151 | 1.206 | 1.017 | 1.294 |
| CCAG | 1.219 | 1.173 | 1.057 | 1.107 | 1.137 |

## V5. Does CNN transfer track codon-position signal? (Obs 10)

| genome | genome_gc | GC1 | GC2 | GC3 | GC3_minus_GC12 | phase_contrast | cnn_auc_penta | cnn_auc_tetra |
|---|---|---|---|---|---|---|---|---|
| E. coli (20 test genomes) | 0.506 | 0.587 | 0.408 | 0.555 | 0.057 | 0.127 | 0.913 | 0.934 |
| Pseudomonas | 0.666 | 0.687 | 0.451 | 0.878 | 0.310 | 0.253 | 0.971 | 0.977 |
| Salmonella | 0.522 | 0.593 | 0.413 | 0.596 | 0.093 | 0.139 | 0.922 | 0.952 |
| Bacillus | 0.435 | 0.523 | 0.358 | 0.445 | 0.005 | 0.112 | 0.817 | 0.822 |
| Staphylococcus | 0.329 | 0.457 | 0.324 | 0.226 | -0.165 | 0.147 | 0.728 | 0.747 |
| Mycobacterium | 0.656 | 0.679 | 0.500 | 0.798 | 0.209 | 0.202 | 0.940 | 0.943 |
| Klebsiella | 0.571 | 0.622 | 0.423 | 0.705 | 0.183 | 0.184 | 0.929 | 0.937 |

Spearman correlations (7 genomes, so only large effects are detectable):

| predictor | cnn_auc | spearman_rho | p | genomes |
|---|---|---|---|---|
| GC3_minus_GC12 | cnn_auc_penta | 1.000 | 0.000 | 7 |
| GC3_minus_GC12 | cnn_auc_tetra | 0.893 | 0.007 | 7 |
| phase_contrast | cnn_auc_penta | 0.786 | 0.036 | 7 |
| phase_contrast | cnn_auc_tetra | 0.607 | 0.148 | 7 |
| genome_gc | cnn_auc_penta | 1.000 | 0.000 | 7 |
| genome_gc | cnn_auc_tetra | 0.893 | 0.007 | 7 |
| GC3 | cnn_auc_penta | 1.000 | 0.000 | 7 |
| GC3 | cnn_auc_tetra | 0.893 | 0.007 | 7 |

## V6. Codon embeddings: synonymy or codon boxes? (Obs 6)

Mean centred cosine. Synonymous pairs that do NOT share their first two letters are the 6-codon families' cross-box pairs (Leu TTR/CTN, Ser TCN/AGY, Arg CGN/AGR).

| synonymous | same_first_two_letters | pairs | cos_codon | cos_within_gene | cos_across_genes | cos_genome_k3 |
|---|---|---|---|---|---|---|
| False | False | 1718 | -0.027 | -0.020 | -0.014 | -0.034 |
| False | True | 25 | 0.145 | 0.216 | -0.082 | 0.369 |
| True | False | 24 | -0.021 | 0.134 | -0.039 | 0.032 |
| True | True | 63 | 0.250 | 0.154 | -0.037 | 0.287 |
