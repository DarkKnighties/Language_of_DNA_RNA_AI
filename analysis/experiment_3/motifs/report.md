# Experiment 3 — Step 06: words enriched beyond 4-mer statistics

Window length 200 bp; real vs tetra shuffle; 8-mers merged with their reverse complement; min real count 30.

## intergenic

| word | reverse complement | real | shuffled | log2 enrichment | known motif |
|---|---|---|---|---|---|
| CTCTAGAC | GTCTAGAG | 36 | 4 | 2.89 |  |
| GACTAGTC | GACTAGTC | 35 | 4 | 2.85 |  |
| ACTCGGAC | GTCCGAGT | 68 | 9 | 2.79 |  |
| GGACTCGA | TCGAGTCC | 142 | 21 | 2.70 | tRNA T-arm |
| CTGAGCTA | TAGCTCAG | 691 | 111 | 2.63 | tRNA D-arm |
| CCGGCCTA | TAGGCCGG | 447 | 81 | 2.45 | REP palindrome |
| AGGTTCGA | TCGAACCT | 489 | 89 | 2.44 | tRNA T-arm |
| GGACTAGA | TCTAGTCC | 42 | 7 | 2.43 |  |
| CCGCATCC | GGATGCGG | 805 | 150 | 2.42 | REP palindrome |
| ATTCGAAC | GTTCGAAT | 516 | 99 | 2.37 | tRNA T-arm |
| CCGACCTA | TAGGTCGG | 217 | 42 | 2.34 |  |
| TCTACCAA | TTGGTAGA | 379 | 76 | 2.30 | tRNA D-arm |
| AGACGCGC | GCGCGTCT | 304 | 62 | 2.28 | REP palindrome |
| GCTCTACC | GGTAGAGC | 318 | 66 | 2.25 | tRNA D-arm |
| CAGGCCTA | TAGGCCTG | 511 | 107 | 2.25 | REP palindrome |
| ATGCGGCG | CGCCGCAT | 773 | 164 | 2.23 | REP palindrome |
| GACTAGAC | GTCTAGTC | 41 | 8 | 2.22 |  |
| CACGCCGC | GCGGCGTG | 386 | 83 | 2.20 | REP palindrome |
| AGCGTCGC | GCGACGCT | 527 | 114 | 2.20 | REP palindrome |
| AAGACGCG | CGCGTCTT | 531 | 117 | 2.17 | REP palindrome |
| GATGCGGC | GCCGCATC | 824 | 182 | 2.17 | REP palindrome |
| ACGCCGCA | TGCGGCGT | 681 | 151 | 2.17 | REP palindrome |
| GTGCTCTA | TAGAGCAC | 205 | 45 | 2.16 | tRNA D-arm |
| ATGCGACG | CGTCGCAT | 500 | 111 | 2.16 | REP palindrome |
| ACTCGAAC | GTTCGAGT | 301 | 67 | 2.15 | tRNA T-arm |
| GCGCTAGC | GCTAGCGC | 145 | 32 | 2.15 |  |
| GGATTCGA | TCGAATCC | 480 | 108 | 2.14 | tRNA T-arm |
| ACTGAGCT | AGCTCAGT | 466 | 106 | 2.13 | tRNA D-arm |
| CTACCAAC | GTTGGTAG | 312 | 71 | 2.12 | tRNA D-arm |
| CGAGTCCA | TGGACTCG | 112 | 25 | 2.12 |  |

## coding

| word | reverse complement | real | shuffled | log2 enrichment | known motif |
|---|---|---|---|---|---|
| CTCGACTA | TAGTCGAG | 40 | 9 | 2.04 |  |
| GTTAGACA | TGTCTAAC | 47 | 12 | 1.88 |  |
| GACCTATA | TATAGGTC | 42 | 11 | 1.84 |  |
| GATCCCTA | TAGGGATC | 48 | 13 | 1.81 |  |
| CTAATCCC | GGGATTAG | 57 | 17 | 1.69 |  |
| AGGCCGAG | CTCGGCCT | 101 | 31 | 1.67 |  |
| CCTAATTC | GAATTAGG | 34 | 10 | 1.67 |  |
| GATCTCTA | TAGAGATC | 99 | 31 | 1.64 |  |
| CAGGCCAA | TTGGCCTG | 386 | 124 | 1.63 |  |
| GACAGCTA | TAGCTGTC | 89 | 30 | 1.54 |  |
| CTCACGAG | CTCGTGAG | 48 | 16 | 1.53 |  |
| GTGACCTA | TAGGTCAC | 48 | 16 | 1.53 |  |
| GGCCCTTA | TAAGGGCC | 36 | 12 | 1.51 |  |
| CATAGGCC | GGCCTATG | 64 | 22 | 1.50 |  |
| CTCGGACA | TGTCCGAG | 44 | 15 | 1.49 |  |
| GACTCCCC | GGGGAGTC | 45 | 16 | 1.44 |  |
| GAGGCCGA | TCGGCCTC | 85 | 31 | 1.43 |  |
| ATCCTCAA | TTGAGGAT | 187 | 69 | 1.43 |  |
| CCCTCAAG | CTTGAGGG | 31 | 11 | 1.42 |  |
| ATATAGTC | GACTATAT | 67 | 25 | 1.39 |  |
| TAACCCCA | TGGGGTTA | 127 | 48 | 1.39 |  |
| CGGACATA | TATGTCCG | 79 | 30 | 1.37 |  |
| AGCTTGTC | GACAAGCT | 102 | 40 | 1.33 |  |
| GCTTAAGC | GCTTAAGC | 99 | 39 | 1.32 |  |
| CCTCAAGC | GCTTGAGG | 74 | 29 | 1.32 |  |
| AGGCCAAT | ATTGGCCT | 162 | 65 | 1.30 |  |
| CCTCTATA | TATAGAGG | 31 | 12 | 1.30 |  |
| ACGAATAC | GTATTCGT | 175 | 71 | 1.29 |  |
| CATAGCTA | TAGCTATG | 38 | 15 | 1.29 |  |
| CTACGTGA | TCACGTAG | 79 | 32 | 1.28 |  |

## Motif families among the top words

| region | Shine-Dalgarno (RBS) | Promoter -10 box | Promoter -35 box | Terminator poly-T | Chi site | REP palindrome | ERIC | tRNA D-arm | tRNA T-arm | (no known motif) |
|---|---|---|---|---|---|---|---|---|---|---|
| intergenic | 0 | 0 | 0 | 0 | 0 | 11 | 0 | 6 | 5 | 8 |
| coding | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 30 |
