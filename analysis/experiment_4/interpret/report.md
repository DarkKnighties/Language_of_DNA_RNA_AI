# Experiment 4 - Step 07: what did the models learn?

## A. Words the HP/NHP model relies on

Median within-class project R2 over all 6-mers: 0.65 (reference for what an arbitrary word looks like).

| word | pushes_toward | coefficient | freq_HP | freq_NHP | within_class_project_R2 | known_element |
|---|---|---|---|---|---|---|
| AACATG | HP | 0.162 | 0.000487 | 0.000483 | 0.55 |  |
| AGGAAG | HP | 0.142 | 0.000496 | 0.00049 | 0.672 |  |
| AGGCAA | HP | 0.125 | 0.00055 | 0.000549 | 0.679 |  |
| GGAAGA | HP | 0.124 | 0.000744 | 0.00074 | 0.571 |  |
| CTAGAG | HP | 0.117 | 1.62e-05 | 1.54e-05 | 0.529 |  |
| CAGGCA | HP | 0.11 | 0.000915 | 0.000908 | 0.703 |  |
| AATCCT | HP | 0.106 | 0.000388 | 0.000383 | 0.664 |  |
| CCCCAG | HP | 0.103 | 0.000472 | 0.000468 | 0.452 |  |
| CCAGGA | HP | 0.0988 | 0.000528 | 0.000522 | 0.296 |  |
| CCTTAG | HP | 0.0943 | 9.95e-05 | 9.9e-05 | 0.607 |  |
| AGAGAC | HP | 0.0939 | 0.000194 | 0.000191 | 0.643 |  |
| ATTGGA | HP | 0.0938 | 0.000135 | 0.000134 | 0.52 |  |
| AAGGCA | HP | 0.0935 | 0.000533 | 0.000532 | 0.574 |  |
| ACTCAA | HP | 0.0909 | 0.000341 | 0.000341 | 0.627 |  |
| CCTGGA | HP | 0.0907 | 0.000505 | 0.000497 | 0.259 |  |
| AGTACC | NHP | -0.121 | 0.000366 | 0.000369 | 0.631 |  |
| AATACG | NHP | -0.119 | 0.000564 | 0.000567 | 0.553 |  |
| ACGGCT | NHP | -0.118 | 0.000509 | 0.000511 | 0.545 |  |
| CGTACA | NHP | -0.116 | 0.000311 | 0.000312 | 0.568 |  |
| GTTGTA | NHP | -0.116 | 0.000374 | 0.000377 | 0.715 |  |
| CACCTA | NHP | -0.115 | 0.000151 | 0.000154 | 0.56 |  |
| GTGGAA | NHP | -0.111 | 0.000559 | 0.000561 | 0.604 |  |
| ATATAG | NHP | -0.109 | 0.000219 | 0.000222 | 0.64 |  |
| CCCAGA | NHP | -0.103 | 0.000417 | 0.000418 | 0.521 |  |
| CCATAG | NHP | -0.103 | 0.000218 | 0.000218 | 0.462 |  |
| GCACGA | NHP | -0.1 | 0.00038 | 0.000382 | 0.666 |  |
| GGGTAA | NHP | -0.1 | 0.000588 | 0.000591 | 0.468 |  |
| TATAGA | NHP | -0.0974 | 0.000177 | 0.000182 | 0.568 |  |
| AAGGGC | NHP | -0.0941 | 0.000331 | 0.00033 | 0.577 |  |
| ATGTCG | NHP | -0.0918 | 0.000504 | 0.000509 | 0.558 |  |

Stability of the top-50 words across folds:

| scheme | folds | mean_jaccard_top50_between_folds | mean_overlap_with_full_model_top50 |
|---|---|---|---|
| S1 random genome folds | 5 | 0.278 | 0.608 |
| S3 lab + lineage held out | 11 | 0.294 | 0.520 |

## B. CNN filters

Importance = drop in test AUC when the filter is switched off. Period-3 score: real windows vs the same windows mono-shuffled. Known-element match = mean probability the filter's PWM gives to the element's letters over >= 6 aligned positions (0.25 = random); an element is named only if the match beats the best match to 20 letter-shuffled copies of all known elements.

### cnn_L200_penta

cnn_L200_penta: test AUC 0.912 on these windows; 22/64 filters with period-3 excess > 0.05; 4 filters match a known element. Top filter importance 0.005.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 7 | 0.005 | 10.011 | ACGGTgCAG |  | 0.552 | 0.682 | 0.101 | 0.011 |
| 41 | 0.002 | 9.035 | ntCACGGct |  | 0.561 | 0.674 | -0.003 | -0.083 |
| 44 | 0.002 | 8.483 | naGGAAGGn |  | 0.712 | 0.829 | 0.034 | 0.025 |
| 16 | 0.002 | 9.996 | TnTTATCAA | Promoter -35 | 0.744 | 0.704 | 0.105 | 0.024 |
| 6 | 0.002 | 8.570 | CcTaTACCc |  | 0.541 | 0.615 | -0.029 | -0.060 |
| 43 | 0.001 | 8.827 | CnngcCAAt | Promoter -35 | 0.685 | 0.671 | 0.001 | -0.002 |
| 42 | 0.001 | 9.071 | GATCAATaA |  | 0.486 | 0.652 | 0.031 | -0.017 |
| 11 | 0.001 | 8.923 | GTATCAcCt |  | 0.540 | 0.679 | 0.167 | 0.136 |
| 39 | 0.001 | 9.415 | TCGCTTTCT |  | 0.578 | 0.623 | -0.046 | -0.097 |
| 55 | 0.001 | 8.349 | ATAtGTGAA |  | 0.553 | 0.657 | -0.095 | -0.122 |
| 9 | 0.001 | 8.811 | TTTATGTgG |  | 0.615 | 0.622 | -0.113 | -0.138 |
| 33 | 0.001 | 8.912 | nTGGGAgna |  | 0.591 | 0.697 | 0.047 | 0.002 |

Logos: `cnn_logos_cnn_L200_penta.png`.

### cnn_L200_tetra

cnn_L200_tetra: test AUC 0.932 on these windows; 19/64 filters with period-3 excess > 0.05; 2 filters match a known element. Top filter importance 0.006.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 47 | 0.006 | 8.699 | GGTCGCTTC |  | 0.573 | 0.655 | -0.020 | -0.013 |
| 6 | 0.004 | 8.845 | nCagTACAt |  | 0.557 | 0.659 | -0.032 | -0.068 |
| 24 | 0.003 | 8.508 | CGAnGCccC |  | 0.600 | 0.676 | 0.030 | 0.018 |
| 55 | 0.002 | 10.509 | ACCAGGCCG |  | 0.705 | 0.757 | -0.039 | -0.099 |
| 11 | 0.002 | 9.695 | GTACCAcCn |  | 0.643 | 0.818 | 0.254 | 0.201 |
| 40 | 0.002 | 9.356 | GnTGCCAAC |  | 0.655 | 0.679 | 0.154 | 0.110 |
| 9 | 0.002 | 9.349 | GCTGgGAaG |  | 0.597 | 0.759 | 0.031 | 0.011 |
| 43 | 0.002 | 8.979 | TGGcGCACT |  | 0.610 | 0.679 | -0.051 | -0.071 |
| 52 | 0.002 | 9.463 | AaCcTTTCG |  | 0.672 | 0.680 | -0.018 | -0.033 |
| 26 | 0.002 | 9.023 | tAATGGTaC |  | 0.510 | 0.639 | 0.059 | 0.024 |
| 45 | 0.002 | 9.492 | GCgGATATC |  | 0.527 | 0.712 | 0.103 | 0.015 |
| 32 | 0.002 | 8.724 | tTCGCAcGG |  | 0.570 | 0.666 | -0.085 | -0.106 |

Logos: `cnn_logos_cnn_L200_tetra.png`.

### cnn_L200_tri

cnn_L200_tri: test AUC 0.962 on these windows; 17/64 filters with period-3 excess > 0.05; 4 filters match a known element. Top filter importance 0.004.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 15 | 0.004 | 10.037 | GGGGAAAAA |  | 0.481 | 0.677 | 0.070 | 0.051 |
| 26 | 0.002 | 8.473 | ctTTGGTCC |  | 0.556 | 0.630 | -0.004 | -0.031 |
| 9 | 0.002 | 9.106 | TTTGtGTCg |  | 0.458 | 0.640 | 0.053 | -0.022 |
| 7 | 0.001 | 9.650 | GCGGGGATt |  | 0.567 | 0.699 | 0.207 | 0.137 |
| 24 | 0.001 | 9.238 | GAAcGCCAc |  | 0.532 | 0.692 | -0.119 | -0.127 |
| 14 | 0.001 | 9.206 | GGGCGCaGa |  | 0.537 | 0.683 | -0.100 | -0.125 |
| 49 | 0.001 | 7.483 | CCtaGGATn |  | 0.503 | 0.619 | 0.015 | 0.007 |
| 47 | 0.001 | 9.137 | GAtGGCcTC |  | 0.550 | 0.651 | 0.022 | 0.005 |
| 19 | 0.001 | 9.446 | TCCCCaCCA |  | 0.734 | 0.734 | 0.096 | 0.033 |
| 6 | 0.001 | 9.134 | GctATACCC |  | 0.616 | 0.676 | -0.160 | -0.173 |
| 43 | 0.001 | 8.795 | nttTCGAAG |  | 0.567 | 0.688 | 0.014 | 0.002 |
| 38 | 0.001 | 8.477 | ACCTtCGAn |  | 0.580 | 0.616 | -0.169 | -0.206 |

Logos: `cnn_logos_cnn_L200_tri.png`.

### cnn_L500_penta

cnn_L500_penta: test AUC 0.887 on these windows; 29/64 filters with period-3 excess > 0.05; 1 filters match a known element. Top filter importance 0.001.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 53 | 0.001 | 9.270 | CCGTATtnT |  | 0.539 | 0.745 | -0.177 | -0.193 |
| 2 | 0.001 | 9.943 | CtGcCAGCA |  | 0.542 | 0.638 | 0.033 | -0.008 |
| 33 | 0.001 | 8.483 | gaGAACGGA |  | 0.563 | 0.607 | 0.082 | 0.048 |
| 4 | 0.001 | 9.040 | nTGCACTTC |  | 0.508 | 0.687 | -0.035 | -0.087 |
| 25 | 0.001 | 8.985 | GnCgCCGAC |  | 0.552 | 0.692 | 0.325 | 0.316 |
| 35 | 0.001 | 10.106 | gATCATCaT |  | 0.630 | 0.692 | 0.443 | 0.334 |
| 21 | 0.001 | 7.694 | cngACCTTg |  | 0.584 | 0.702 | 0.032 | 0.008 |
| 42 | 0.001 | 10.222 | GATcATAAT |  | 0.641 | 0.643 | 0.347 | 0.280 |
| 47 | 0.001 | 8.599 | GGTGCCTTC |  | 0.601 | 0.679 | 0.015 | 0.015 |
| 52 | 0.001 | 9.205 | AnCCGTTCG |  | 0.703 | 0.728 | -0.078 | -0.099 |
| 7 | 0.001 | 9.647 | GCtGaGCGa |  | 0.613 | 0.762 | -0.040 | -0.093 |
| 43 | 0.001 | 8.979 | tcACCGAAc |  | 0.541 | 0.672 | -0.117 | -0.132 |

Logos: `cnn_logos_cnn_L500_penta.png`.

### cnn_L500_tetra

cnn_L500_tetra: test AUC 0.912 on these windows; 26/64 filters with period-3 excess > 0.05; 0 filters match a known element. Top filter importance 0.002.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 11 | 0.002 | 8.352 | GTAGCACCa |  | 0.672 | 0.693 | 0.282 | 0.253 |
| 43 | 0.002 | 8.591 | gtTTCCAAC |  | 0.582 | 0.649 | -0.014 | -0.037 |
| 3 | 0.001 | 8.696 | GTAAGCGTA |  | 0.537 | 0.650 | -0.142 | -0.165 |
| 55 | 0.001 | 8.910 | nTCTGGGtg |  | 0.556 | 0.663 | -0.205 | -0.235 |
| 15 | 0.001 | 8.839 | gGAGCaATA |  | 0.645 | 0.715 | -0.054 | -0.088 |
| 33 | 0.001 | 8.842 | TtGAACCGt |  | 0.587 | 0.692 | 0.107 | 0.068 |
| 6 | 0.001 | 9.488 | gcCTTACCC |  | 0.584 | 0.671 | -0.176 | -0.194 |
| 40 | 0.001 | 9.144 | GTTGCnnCG |  | 0.673 | 0.678 | 0.292 | 0.240 |
| 46 | 0.001 | 9.883 | tGGCGAAAG |  | 0.548 | 0.676 | 0.206 | 0.149 |
| 36 | 0.001 | 9.224 | CCAGTCCGC |  | 0.586 | 0.698 | -0.105 | -0.128 |
| 44 | 0.001 | 9.498 | TGATATCAC |  | 0.574 | 0.680 | 0.213 | 0.223 |
| 7 | 0.001 | 9.949 | GCAGGGgAA |  | 0.583 | 0.707 | 0.250 | 0.179 |

Logos: `cnn_logos_cnn_L500_tetra.png`.

### cnn_L500_tri

cnn_L500_tri: test AUC 0.940 on these windows; 23/64 filters with period-3 excess > 0.05; 1 filters match a known element. Top filter importance 0.003.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 15 | 0.003 | 9.659 | GGGGAAAAA |  | 0.504 | 0.662 | 0.104 | 0.080 |
| 2 | 0.002 | 9.788 | ACGGnAGAa |  | 0.504 | 0.693 | 0.320 | 0.288 |
| 47 | 0.002 | 9.079 | GATGGCtTC |  | 0.577 | 0.655 | 0.005 | 0.001 |
| 19 | 0.001 | 8.976 | TcCTCgCCg |  | 0.587 | 0.730 | 0.111 | 0.047 |
| 7 | 0.001 | 9.428 | GCGGGGCaa |  | 0.554 | 0.734 | 0.201 | 0.131 |
| 16 | 0.001 | 9.449 | TTCCTGTAC |  | 0.578 | 0.645 | 0.315 | 0.274 |
| 6 | 0.001 | 8.856 | gCCATACCC |  | 0.653 | 0.687 | -0.146 | -0.163 |
| 3 | 0.001 | 9.946 | aCGAGCnGn |  | 0.633 | 0.718 | 0.004 | -0.017 |
| 37 | 0.001 | 8.880 | gAGGATAAG |  | 0.603 | 0.659 | 0.361 | 0.322 |
| 57 | 0.001 | 9.077 | TCTGCTTGG |  | 0.582 | 0.644 | 0.033 | -0.041 |
| 26 | 0.001 | 7.926 | CATaGGTcC |  | 0.573 | 0.591 | -0.077 | -0.088 |
| 44 | 0.001 | 8.721 | TCATAgcAt |  | 0.584 | 0.703 | 0.164 | 0.172 |

Logos: `cnn_logos_cnn_L500_tri.png`.

### cnn_15ep_L200_penta

cnn_15ep_L200_penta: test AUC 0.903 on these windows; 27/64 filters with period-3 excess > 0.05; 2 filters match a known element. Top filter importance 0.001.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 7 | 0.001 | 9.970 | ACGGnGCaG |  | 0.592 | 0.721 | 0.097 | 0.028 |
| 44 | 0.001 | 9.681 | TcATAATTT |  | 0.628 | 0.680 | 0.111 | 0.103 |
| 14 | 0.001 | 9.103 | AaGCGCAca |  | 0.574 | 0.746 | -0.017 | -0.065 |
| 26 | 0.001 | 8.734 | cAAaGGTtT |  | 0.511 | 0.648 | -0.117 | -0.132 |
| 9 | 0.001 | 8.948 | nTTGGncGG |  | 0.612 | 0.706 | -0.006 | -0.020 |
| 42 | 0.001 | 9.677 | tATCATaAT |  | 0.649 | 0.649 | 0.255 | 0.172 |
| 2 | 0.001 | 9.067 | AtgacAGAA |  | 0.515 | 0.623 | 0.075 | 0.053 |
| 31 | 0.001 | 9.534 | GAAGTTCAt |  | 0.559 | 0.674 | 0.164 | 0.114 |
| 35 | 0.001 | 9.903 | gATCATCAT |  | 0.611 | 0.648 | 0.420 | 0.323 |
| 55 | 0.001 | 8.664 | aTCTGGGAA |  | 0.532 | 0.700 | -0.087 | -0.156 |
| 23 | 0.001 | 10.312 | tTGTTGATG |  | 0.582 | 0.777 | 0.254 | 0.188 |
| 13 | 0.001 | 10.264 | GATGGTGAT |  | 0.574 | 0.666 | 0.475 | 0.390 |

Logos: `cnn_logos_cnn_15ep_L200_penta.png`.

### cnn_15ep_L200_tetra

cnn_15ep_L200_tetra: test AUC 0.921 on these windows; 22/64 filters with period-3 excess > 0.05; 1 filters match a known element. Top filter importance 0.003.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 7 | 0.003 | 9.598 | ACGGnGcaG |  | 0.560 | 0.710 | 0.101 | 0.037 |
| 43 | 0.001 | 8.895 | nTTACAACg |  | 0.557 | 0.691 | -0.008 | -0.016 |
| 6 | 0.001 | 8.637 | ngcATACCC |  | 0.579 | 0.678 | -0.195 | -0.193 |
| 47 | 0.001 | 8.836 | GGTGGCtTC |  | 0.550 | 0.700 | -0.018 | -0.016 |
| 44 | 0.001 | 9.222 | TAATAnCAC |  | 0.556 | 0.744 | 0.260 | 0.274 |
| 17 | 0.001 | 9.812 | CAGCnCtTT |  | 0.536 | 0.684 | 0.079 | 0.044 |
| 40 | 0.001 | 9.184 | GTTGCgACG |  | 0.669 | 0.675 | 0.191 | 0.153 |
| 11 | 0.001 | 8.697 | GTACCAcCc |  | 0.598 | 0.791 | 0.214 | 0.158 |
| 23 | 0.001 | 8.741 | TtGGTtATG |  | 0.470 | 0.650 | 0.008 | 0.001 |
| 19 | 0.001 | 8.669 | TcCTCnCCG |  | 0.588 | 0.717 | 0.234 | 0.187 |
| 55 | 0.001 | 8.118 | AtCTATGgA |  | 0.500 | 0.654 | -0.095 | -0.116 |
| 53 | 0.001 | 8.826 | CCGTAtCnn |  | 0.599 | 0.750 | -0.158 | -0.180 |

Logos: `cnn_logos_cnn_15ep_L200_tetra.png`.

### cnn_15ep_L200_tri

cnn_15ep_L200_tri: test AUC 0.950 on these windows; 18/64 filters with period-3 excess > 0.05; 3 filters match a known element. Top filter importance 0.002.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 15 | 0.002 | 9.920 | GGGGAAAAA |  | 0.489 | 0.671 | 0.066 | 0.047 |
| 24 | 0.001 | 9.553 | GAAcGCCAg |  | 0.583 | 0.693 | -0.121 | -0.129 |
| 7 | 0.001 | 9.646 | GCGGGGAaT |  | 0.544 | 0.684 | 0.156 | 0.091 |
| 9 | 0.001 | 9.114 | TTTCGGTCg |  | 0.504 | 0.633 | 0.070 | -0.001 |
| 14 | 0.001 | 9.337 | GgGCGCAGa |  | 0.522 | 0.711 | -0.135 | -0.157 |
| 57 | 0.001 | 9.222 | TCTGcTTGG |  | 0.657 | 0.659 | -0.028 | -0.087 |
| 19 | 0.001 | 9.449 | TcCCCgCCA |  | 0.720 | 0.734 | 0.094 | 0.037 |
| 26 | 0.001 | 8.319 | CATtGGTCC |  | 0.545 | 0.611 | -0.043 | -0.061 |
| 45 | 0.001 | 9.207 | GnGGAGATG |  | 0.567 | 0.696 | 0.102 | 0.047 |
| 43 | 0.001 | 8.546 | ngTTCGAAG |  | 0.589 | 0.669 | 0.000 | -0.006 |
| 6 | 0.001 | 9.205 | GctTTACCC |  | 0.613 | 0.661 | -0.155 | -0.167 |
| 49 | 0.001 | 7.404 | CCTnAGATc |  | 0.508 | 0.639 | 0.005 | 0.001 |

Logos: `cnn_logos_cnn_15ep_L200_tri.png`.

### cnn_15ep_L500_penta

cnn_15ep_L500_penta: test AUC 0.875 on these windows; 37/64 filters with period-3 excess > 0.05; 3 filters match a known element. Top filter importance 0.002.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 55 | 0.002 | 8.877 | tTACGGGTa |  | 0.535 | 0.665 | -0.180 | -0.244 |
| 3 | 0.001 | 9.772 | nCAAACCGa | tRNA T-arm | 0.694 | 0.666 | -0.205 | -0.231 |
| 47 | 0.001 | 8.843 | GATGCCTTC |  | 0.547 | 0.648 | 0.032 | 0.022 |
| 44 | 0.001 | 8.842 | nCATAACGT |  | 0.511 | 0.693 | 0.113 | 0.066 |
| 29 | 0.001 | 9.480 | TCTgTCAGC |  | 0.644 | 0.728 | 0.076 | 0.036 |
| 39 | 0.001 | 9.719 | GCTGTTTaC |  | 0.569 | 0.687 | -0.074 | -0.121 |
| 25 | 0.001 | 8.912 | AnCTTCGGC |  | 0.558 | 0.653 | 0.133 | 0.120 |
| 24 | 0.001 | 8.833 | GAAcGCaCC |  | 0.554 | 0.678 | -0.047 | -0.063 |
| 21 | 0.001 | 9.241 | TgAACGgCT | REP palindrome | 0.699 | 0.696 | 0.265 | 0.246 |
| 2 | 0.001 | 9.652 | ACGgcAGCA |  | 0.560 | 0.730 | 0.060 | 0.007 |
| 15 | 0.001 | 9.578 | GgnGCCATC |  | 0.607 | 0.697 | -0.021 | -0.066 |
| 54 | 0.001 | 9.255 | GCCtAGCGC |  | 0.515 | 0.627 | 0.025 | 0.024 |

Logos: `cnn_logos_cnn_15ep_L500_penta.png`.

### cnn_15ep_L500_tetra

cnn_15ep_L500_tetra: test AUC 0.894 on these windows; 25/64 filters with period-3 excess > 0.05; 1 filters match a known element. Top filter importance 0.001.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 55 | 0.001 | 8.276 | tCCtGGGaC |  | 0.463 | 0.609 | -0.178 | -0.204 |
| 7 | 0.001 | 9.285 | ACGGgGCng |  | 0.610 | 0.661 | 0.041 | -0.020 |
| 6 | 0.001 | 9.130 | ccCAGACCg |  | 0.519 | 0.680 | -0.186 | -0.210 |
| 53 | 0.001 | 9.050 | CCGTATccn |  | 0.593 | 0.750 | -0.082 | -0.129 |
| 47 | 0.001 | 9.319 | GATGGCtTC |  | 0.561 | 0.666 | 0.026 | 0.021 |
| 3 | 0.001 | 9.328 | TgAAGGCGA |  | 0.626 | 0.721 | 0.006 | -0.026 |
| 14 | 0.001 | 8.659 | aAGCTgTCC |  | 0.587 | 0.697 | 0.006 | -0.047 |
| 11 | 0.001 | 8.661 | GTgGCAcCC |  | 0.617 | 0.723 | 0.208 | 0.163 |
| 40 | 0.001 | 9.117 | GTTGCcAcG |  | 0.651 | 0.684 | 0.103 | 0.076 |
| 44 | 0.001 | 9.498 | TGATgGCnC |  | 0.631 | 0.672 | 0.167 | 0.127 |
| 63 | 0.000 | 8.623 | nTGGAAcCg |  | 0.623 | 0.668 | -0.112 | -0.125 |
| 2 | 0.000 | 9.058 | ACGgtTGAA |  | 0.551 | 0.653 | 0.066 | 0.022 |

Logos: `cnn_logos_cnn_15ep_L500_tetra.png`.

### cnn_15ep_L500_tri

cnn_15ep_L500_tri: test AUC 0.930 on these windows; 27/64 filters with period-3 excess > 0.05; 3 filters match a known element. Top filter importance 0.005.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 15 | 0.005 | 9.816 | GGGGAAAAA |  | 0.518 | 0.673 | 0.058 | 0.039 |
| 55 | 0.002 | 8.692 | gTACAgnTC |  | 0.534 | 0.582 | -0.235 | -0.254 |
| 21 | 0.001 | 8.593 | cGAACCTnn | tRNA T-arm | 0.788 | 0.662 | 0.046 | 0.024 |
| 7 | 0.001 | 9.999 | GCGCAcCaA |  | 0.581 | 0.689 | -0.083 | -0.131 |
| 47 | 0.001 | 9.226 | GATGGCcTC |  | 0.550 | 0.664 | 0.049 | 0.032 |
| 3 | 0.001 | 9.482 | AGAAGGcGA |  | 0.707 | 0.710 | 0.144 | 0.116 |
| 26 | 0.001 | 8.070 | CAAaGATCC |  | 0.573 | 0.628 | -0.062 | -0.076 |
| 24 | 0.001 | 9.091 | GAAnGCCAg |  | 0.569 | 0.647 | -0.133 | -0.142 |
| 40 | 0.001 | 8.066 | GnTCCnAAG |  | 0.616 | 0.617 | 0.030 | 0.014 |
| 31 | 0.001 | 9.162 | GACGTTCAa |  | 0.592 | 0.656 | 0.055 | 0.003 |
| 14 | 0.001 | 9.330 | AAGCGCAcC |  | 0.590 | 0.744 | -0.154 | -0.168 |
| 2 | 0.001 | 9.475 | ACGGnAGAa |  | 0.496 | 0.730 | 0.148 | 0.107 |

Logos: `cnn_logos_cnn_15ep_L500_tri.png`.

### cnn_coding_L100_tetra

cnn_coding_L100_tetra: test AUC 0.922 on these windows; 19/64 filters with period-3 excess > 0.05; 4 filters match a known element. Top filter importance 0.003.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 47 | 0.003 | 8.992 | GAAGcCTTG |  | 0.521 | 0.583 | 0.042 | 0.038 |
| 24 | 0.003 | 9.152 | CGAAGCcCc | tRNA T-arm | 0.699 | 0.681 | 0.073 | 0.050 |
| 38 | 0.002 | 8.724 | cnCCACGGg |  | 0.550 | 0.677 | -0.016 | -0.043 |
| 55 | 0.002 | 10.134 | nTCTGGcTn |  | 0.651 | 0.689 | -0.078 | -0.165 |
| 27 | 0.002 | 9.755 | naTTGAaAT |  | 0.772 | 0.778 | 0.057 | -0.017 |
| 40 | 0.002 | 9.061 | GTTgCGaCG |  | 0.620 | 0.639 | 0.160 | 0.127 |
| 7 | 0.001 | 9.987 | gCGGTnAcG |  | 0.603 | 0.717 | 0.105 | 0.036 |
| 26 | 0.001 | 9.019 | CATTGGtng |  | 0.617 | 0.726 | -0.015 | -0.031 |
| 6 | 0.001 | 8.772 | nnCATACGC |  | 0.643 | 0.702 | -0.061 | -0.053 |
| 23 | 0.001 | 9.886 | ttGTTAATn |  | 0.610 | 0.755 | 0.027 | 0.000 |
| 30 | 0.001 | 9.212 | GGTGCCCAG |  | 0.538 | 0.650 | 0.007 | -0.003 |
| 11 | 0.001 | 9.241 | gTATCACTg |  | 0.615 | 0.706 | 0.024 | -0.021 |

Logos: `cnn_logos_cnn_coding_L100_tetra.png`.

### cnn_coding_L100_tri

cnn_coding_L100_tri: test AUC 0.954 on these windows; 17/64 filters with period-3 excess > 0.05; 2 filters match a known element. Top filter importance 0.005.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 24 | 0.005 | 8.547 | GGAagCaCC |  | 0.574 | 0.648 | -0.082 | -0.082 |
| 47 | 0.004 | 8.825 | GgTGGCcTC |  | 0.595 | 0.686 | 0.009 | -0.001 |
| 15 | 0.003 | 9.413 | gGGGAAATa |  | 0.455 | 0.698 | 0.064 | 0.041 |
| 16 | 0.003 | 9.698 | TTCCTGCAC |  | 0.567 | 0.630 | 0.363 | 0.335 |
| 9 | 0.003 | 9.882 | GCTGGGCgn |  | 0.613 | 0.875 | -0.027 | -0.054 |
| 11 | 0.003 | 9.473 | TTATCAcCT |  | 0.617 | 0.680 | 0.151 | 0.131 |
| 14 | 0.002 | 9.492 | AGGTGAtCa |  | 0.595 | 0.684 | -0.055 | -0.098 |
| 55 | 0.001 | 8.508 | ATCTGGGtc |  | 0.549 | 0.643 | -0.090 | -0.126 |
| 32 | 0.001 | 9.683 | ctTGCAGGt |  | 0.648 | 0.711 | 0.235 | 0.165 |
| 43 | 0.001 | 9.367 | TtgCCAACG | Promoter -35 | 0.652 | 0.648 | 0.115 | 0.076 |
| 37 | 0.001 | 9.018 | AAGAAGgAA |  | 0.618 | 0.665 | 0.228 | 0.195 |
| 26 | 0.001 | 9.738 | CATTGGCnt |  | 0.610 | 0.712 | -0.004 | -0.022 |

Logos: `cnn_logos_cnn_coding_L100_tri.png`.

### cnn_coding_L200_tetra

cnn_coding_L200_tetra: test AUC 0.918 on these windows; 17/64 filters with period-3 excess > 0.05; 2 filters match a known element. Top filter importance 0.004.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 47 | 0.004 | 9.102 | GGTGGctTC |  | 0.654 | 0.675 | 0.034 | 0.035 |
| 24 | 0.001 | 8.995 | GAACGCgCc |  | 0.632 | 0.663 | 0.060 | 0.034 |
| 11 | 0.001 | 8.908 | ATACCAcCt |  | 0.641 | 0.735 | 0.218 | 0.168 |
| 40 | 0.001 | 8.603 | GTTCCgAGC |  | 0.537 | 0.687 | 0.114 | 0.092 |
| 9 | 0.001 | 9.921 | TCTGcTaGC |  | 0.642 | 0.655 | 0.093 | 0.048 |
| 3 | 0.001 | 9.724 | gCGAACnGC |  | 0.704 | 0.789 | -0.016 | -0.049 |
| 43 | 0.001 | 8.249 | GnTcCCAan |  | 0.564 | 0.716 | -0.014 | -0.055 |
| 53 | 0.001 | 8.954 | cCGTATtnn |  | 0.582 | 0.783 | -0.117 | -0.122 |
| 26 | 0.001 | 8.125 | tATAgGTAT |  | 0.533 | 0.645 | -0.058 | -0.066 |
| 58 | 0.001 | 9.345 | TGAcnATGT |  | 0.572 | 0.654 | 0.134 | 0.093 |
| 14 | 0.001 | 9.914 | ATGCGAtGA |  | 0.608 | 0.667 | -0.043 | -0.074 |
| 42 | 0.000 | 10.448 | GATAAAAAT |  | 0.617 | 0.635 | 0.046 | -0.018 |

Logos: `cnn_logos_cnn_coding_L200_tetra.png`.

### cnn_coding_L200_tri

cnn_coding_L200_tri: test AUC 0.947 on these windows; 22/64 filters with period-3 excess > 0.05; 2 filters match a known element. Top filter importance 0.005.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 24 | 0.005 | 7.962 | GGAgCCCAc |  | 0.593 | 0.625 | -0.100 | -0.099 |
| 47 | 0.003 | 9.444 | GATGGCcTC |  | 0.544 | 0.659 | 0.058 | 0.037 |
| 7 | 0.003 | 8.990 | GCGGATCcg |  | 0.551 | 0.693 | 0.004 | -0.077 |
| 33 | 0.002 | 8.480 | TTGGAaCGn |  | 0.570 | 0.670 | -0.090 | -0.101 |
| 15 | 0.002 | 9.648 | GGGGAAAAa |  | 0.478 | 0.675 | 0.003 | -0.007 |
| 16 | 0.002 | 9.303 | TACCTTCTC |  | 0.647 | 0.665 | 0.371 | 0.332 |
| 11 | 0.002 | 9.984 | tTATCAnCA |  | 0.592 | 0.726 | 0.286 | 0.218 |
| 55 | 0.002 | 8.303 | nCAcGGGCC |  | 0.521 | 0.637 | -0.175 | -0.191 |
| 14 | 0.002 | 8.594 | AGTCTGAgc |  | 0.541 | 0.734 | -0.053 | -0.062 |
| 52 | 0.001 | 9.030 | AtCCGtTCG | tRNA T-arm | 0.642 | 0.636 | -0.031 | -0.050 |
| 26 | 0.001 | 8.131 | CtTtGGTcC |  | 0.530 | 0.644 | -0.027 | -0.037 |
| 30 | 0.001 | 9.414 | TGCGCCAAC |  | 0.599 | 0.712 | -0.008 | -0.004 |

Logos: `cnn_logos_cnn_coding_L200_tri.png`.

### cnn_intergenic_L100_tetra

cnn_intergenic_L100_tetra: test AUC 0.661 on these windows; 10/64 filters with period-3 excess > 0.05; 2 filters match a known element. Top filter importance 0.008.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 5 | 0.008 | 9.465 | CATCcAGAT |  | 0.576 | 0.700 | 0.011 | -0.040 |
| 50 | 0.006 | 8.310 | nGAGCGCTA |  | 0.641 | 0.658 | -0.161 | -0.181 |
| 46 | 0.006 | 9.477 | TGCAGGaAG |  | 0.592 | 0.629 | -0.007 | -0.069 |
| 41 | 0.005 | 8.138 | GTCtTAGnT |  | 0.527 | 0.633 | 0.014 | -0.019 |
| 1 | 0.005 | 9.659 | GATTATTAA |  | 0.584 | 0.703 | 0.053 | 0.065 |
| 56 | 0.005 | 9.483 | ATTnTCAAT |  | 0.645 | 0.645 | 0.066 | 0.034 |
| 28 | 0.004 | 9.406 | TcCttATCn |  | 0.627 | 0.726 | 0.125 | 0.076 |
| 4 | 0.004 | 9.123 | GCACCCATC |  | 0.500 | 0.640 | 0.043 | -0.019 |
| 10 | 0.003 | 9.962 | GCCnGtGGC |  | 0.621 | 0.690 | -0.095 | -0.131 |
| 48 | 0.003 | 10.191 | gGCtGGCGG |  | 0.691 | 0.770 | 0.003 | -0.036 |
| 6 | 0.003 | 9.080 | GcCGTTGTC |  | 0.614 | 0.671 | -0.001 | -0.009 |
| 40 | 0.003 | 9.594 | gTTTTcACG |  | 0.544 | 0.698 | 0.008 | 0.024 |

Logos: `cnn_logos_cnn_intergenic_L100_tetra.png`.

### cnn_intergenic_L100_tri

cnn_intergenic_L100_tri: test AUC 0.841 on these windows; 12/64 filters with period-3 excess > 0.05; 4 filters match a known element. Top filter importance 0.007.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 16 | 0.007 | 9.931 | CAcCATTAA |  | 0.564 | 0.649 | 0.410 | 0.317 |
| 46 | 0.006 | 10.227 | CGnCGAtGc |  | 0.601 | 0.752 | 0.332 | 0.236 |
| 20 | 0.005 | 9.644 | gCGTCGTTG |  | 0.599 | 0.700 | 0.265 | 0.221 |
| 34 | 0.004 | 9.123 | ACAActtGA |  | 0.572 | 0.633 | 0.021 | -0.020 |
| 19 | 0.003 | 8.898 | CACCCTCca |  | 0.594 | 0.646 | 0.134 | 0.034 |
| 6 | 0.003 | 9.137 | aCcnTATCC | REP palindrome | 0.710 | 0.681 | -0.036 | -0.047 |
| 36 | 0.003 | 8.687 | GCcCTGTAa |  | 0.515 | 0.652 | -0.292 | -0.342 |
| 14 | 0.003 | 9.798 | AATCGCGGn |  | 0.509 | 0.713 | -0.179 | -0.189 |
| 4 | 0.003 | 9.237 | aCAAAGGCC |  | 0.616 | 0.661 | -0.053 | -0.100 |
| 37 | 0.003 | 8.751 | AAtaAAAGG |  | 0.578 | 0.675 | 0.101 | 0.118 |
| 52 | 0.003 | 9.420 | GTCAcTTCG |  | 0.585 | 0.663 | 0.122 | 0.073 |
| 40 | 0.002 | 8.829 | GTTCCCAAt |  | 0.592 | 0.665 | -0.058 | -0.064 |

Logos: `cnn_logos_cnn_intergenic_L100_tri.png`.

### cnn_intergenic_L200_tetra

cnn_intergenic_L200_tetra: test AUC 0.699 on these windows; 18/64 filters with period-3 excess > 0.05; 3 filters match a known element. Top filter importance 0.007.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 16 | 0.007 | 9.988 | CACCATCAa |  | 0.725 | 0.753 | 0.408 | 0.325 |
| 28 | 0.006 | 9.328 | TcCTGATCG |  | 0.559 | 0.712 | 0.240 | 0.197 |
| 34 | 0.005 | 9.594 | aCGATCTGa |  | 0.614 | 0.766 | 0.114 | 0.084 |
| 31 | 0.005 | 9.151 | GACGCTcgA |  | 0.646 | 0.679 | 0.320 | 0.243 |
| 62 | 0.004 | 9.316 | CCATATCCA |  | 0.584 | 0.703 | -0.013 | -0.151 |
| 50 | 0.004 | 9.236 | nGTgCGCTG |  | 0.624 | 0.682 | 0.246 | 0.217 |
| 1 | 0.004 | 8.908 | GGGTGnATA |  | 0.586 | 0.657 | -0.142 | -0.193 |
| 41 | 0.004 | 8.782 | AaCTCGGtT |  | 0.544 | 0.634 | 0.032 | 0.012 |
| 8 | 0.004 | 8.807 | aTtnGGATG |  | 0.628 | 0.673 | 0.202 | 0.156 |
| 56 | 0.003 | 10.131 | ATaATGTTa |  | 0.643 | 0.685 | 0.237 | 0.177 |
| 44 | 0.003 | 9.000 | TaATAACAC |  | 0.586 | 0.717 | 0.173 | 0.130 |
| 5 | 0.003 | 9.248 | ccTCcGGCT |  | 0.672 | 0.688 | -0.099 | -0.140 |

Logos: `cnn_logos_cnn_intergenic_L200_tetra.png`.

### cnn_intergenic_L200_tri

cnn_intergenic_L200_tri: test AUC 0.844 on these windows; 19/64 filters with period-3 excess > 0.05; 2 filters match a known element. Top filter importance 0.005.

| filter | auc_drop_when_off | information_bits | consensus | best_known_element | match_score | match_null_max | period3_real | period3_mono_shuffled |
|---|---|---|---|---|---|---|---|---|
| 34 | 0.005 | 9.569 | ATAACCAgA |  | 0.585 | 0.643 | 0.172 | 0.108 |
| 12 | 0.004 | 9.290 | CATaggCCG |  | 0.599 | 0.675 | 0.083 | 0.004 |
| 4 | 0.004 | 9.204 | gCGAAGtCA |  | 0.550 | 0.690 | 0.272 | 0.187 |
| 57 | 0.004 | 9.389 | CGTGCCTGA | REP palindrome | 0.721 | 0.605 | 0.108 | 0.057 |
| 36 | 0.004 | 8.614 | GCAcTCCCn |  | 0.516 | 0.692 | -0.010 | -0.069 |
| 45 | 0.004 | 9.478 | GCGGATATG |  | 0.643 | 0.666 | 0.134 | 0.087 |
| 18 | 0.003 | 9.474 | TGAaATGGT |  | 0.623 | 0.629 | 0.047 | 0.018 |
| 2 | 0.003 | 8.628 | ACGgcCGAC |  | 0.563 | 0.685 | 0.171 | 0.107 |
| 37 | 0.003 | 9.286 | AAtCATAGg |  | 0.555 | 0.581 | 0.307 | 0.304 |
| 3 | 0.003 | 8.577 | gCGTGGgTA |  | 0.614 | 0.735 | -0.042 | -0.104 |
| 17 | 0.002 | 8.582 | cAGTTCCAc |  | 0.549 | 0.690 | -0.015 | -0.020 |
| 27 | 0.002 | 10.015 | ATaAcAAAa |  | 0.630 | 0.652 | 0.152 | 0.124 |

Logos: `cnn_logos_cnn_intergenic_L200_tri.png`.
