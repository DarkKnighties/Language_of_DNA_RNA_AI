# Common, rare and surprising words (80 training genomes, both strands)

Expected counts come from a Markov model that knows every (k-1)-mer count, so O/E far from 1 marks a word whose full length matters, not just its parts.

## k = 4

Most frequent:

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| CAGC | 6499571.00 | 1.04 | Chi recombination site; REP palindrome |
| AAAA | 6339369.00 | 1.01 |  |
| GCGC | 5996088.00 | 0.93 | REP palindrome |
| CGCC | 5979403.00 | 1.25 | REP palindrome |
| CCAG | 5941469.00 | 1.22 | Chi recombination site; REP palindrome |
| GCCA | 5486039.00 | 1.08 | REP palindrome |
| CTGC | 5090202.00 | 0.94 |  |
| CGGC | 4987858.00 | 0.97 | REP palindrome |
| CCGC | 4913265.00 | 0.98 | REP palindrome |
| GAAA | 4875379.00 | 1.01 |  |
| ATCA | 4862086.00 | 1.02 | REP palindrome |
| GGCA | 4829710.00 | 1.19 |  |

Rarest:

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| CTAG | 169322.00 | 0.29 | CTAG (avoided in E. coli) |
| CCTA | 709950.00 | 0.70 | REP palindrome |
| TAGA | 990372.00 | 0.88 | tRNA D-arm |
| ACTA | 1165351.00 | 1.17 |  |
| CTAA | 1304172.00 | 0.86 |  |
| CCTC | 1478636.00 | 0.90 | Shine-Dalgarno (RBS) |
| GGAC | 1510137.00 | 0.73 |  |
| CTAC | 1588737.00 | 1.36 | REP palindrome; tRNA D-arm |
| CCCC | 1619280.00 | 1.07 |  |
| ATAG | 1642989.00 | 1.15 |  |
| AGGG | 1653884.00 | 1.03 |  |
| TATA | 1665642.00 | 0.70 | Promoter -10 box |

Most over-represented (observed / Markov expected):

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| CTAC | 1588737.00 | 1.36 | REP palindrome; tRNA D-arm |
| CTTC | 3670170.00 | 1.33 |  |
| CGCC | 5979403.00 | 1.25 | REP palindrome |
| CATC | 4620101.00 | 1.23 | REP palindrome |
| AATA | 3745771.00 | 1.23 |  |
| CCAG | 5941469.00 | 1.22 | Chi recombination site; REP palindrome |
| CACC | 4105396.00 | 1.21 | Chi recombination site |
| GCAA | 4688604.00 | 1.20 |  |
| ACAA | 2932321.00 | 1.20 |  |
| AGAG | 1920577.00 | 1.19 | tRNA D-arm |
| GGCA | 4829710.00 | 1.19 |  |
| CGAC | 2969855.00 | 1.19 | REP palindrome |

Most under-represented:

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| CTAG | 169322.00 | 0.29 | CTAG (avoided in E. coli) |
| GGCC | 2224188.00 | 0.57 | REP palindrome |
| CCAA | 2337375.00 | 0.67 | tRNA D-arm |
| CAAG | 1689810.00 | 0.68 |  |
| CCTA | 709950.00 | 0.70 | REP palindrome |
| TATA | 1665642.00 | 0.70 | Promoter -10 box |
| GGAC | 1510137.00 | 0.73 |  |
| CTTA | 1739517.00 | 0.77 | REP palindrome |
| GATC | 3271754.00 | 0.78 | Dam methylation site (GATC) |
| AGCT | 2358716.00 | 0.79 | tRNA D-arm |
| CATG | 2702834.00 | 0.81 |  |
| CGCG | 4746756.00 | 0.82 | REP palindrome |

## k = 6

Most frequent:

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| CGCCAG | 914203.00 | 1.00 | REP palindrome |
| GCCAGC | 828311.00 | 0.96 | REP palindrome |
| CCAGCG | 779897.00 | 1.06 | REP palindrome |
| CCAGCA | 681669.00 | 0.94 |  |
| CAGCGC | 659549.00 | 1.07 |  |
| CGCCGC | 630975.00 | 1.09 | REP palindrome |
| CAGCAG | 629428.00 | 0.97 |  |
| CTGGCA | 616530.00 | 1.01 |  |
| GAAAAA | 606596.00 | 1.12 |  |
| TCGCCA | 601588.00 | 1.01 |  |
| CCGCCA | 597999.00 | 1.05 |  |
| AAAAAA | 597201.00 | 0.86 |  |

Rarest:

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| CCTAGG | 3780.00 | 0.92 |  |
| CCTAGA | 4471.00 | 0.96 |  |
| CTAGAC | 4776.00 | 0.93 |  |
| CTAGGA | 5177.00 | 1.32 |  |
| TCTAGA | 6244.00 | 1.20 |  |
| CTAGAG | 6469.00 | 0.91 |  |
| ACCTAG | 6746.00 | 0.83 |  |
| CCCTAG | 6763.00 | 1.23 |  |
| ACTAGG | 7648.00 | 1.01 |  |
| CTAGGC | 7759.00 | 0.88 |  |
| CTAGTC | 8610.00 | 0.79 |  |
| ATCTAG | 8894.00 | 1.08 |  |

Most over-represented (observed / Markov expected):

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| GCCGGA | 466421.00 | 1.47 | REP palindrome |
| AGCGCC | 486876.00 | 1.46 |  |
| CGGCCC | 139168.00 | 1.44 |  |
| CCCGGC | 317129.00 | 1.37 |  |
| TAACTA | 81525.00 | 1.36 |  |
| CAGCTC | 261337.00 | 1.35 |  |
| TAAGGA | 103403.00 | 1.34 |  |
| CTAGGA | 5177.00 | 1.32 |  |
| CCATGC | 247925.00 | 1.32 |  |
| TAGACA | 54973.00 | 1.32 |  |
| AGGCCG | 200293.00 | 1.30 | REP palindrome |
| GGGTTA | 195741.00 | 1.30 |  |

Most under-represented:

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| GGCGCC | 27470.00 | 0.08 |  |
| GCCGGC | 64176.00 | 0.20 |  |
| GGGCCC | 14848.00 | 0.24 |  |
| GAGCTC | 29336.00 | 0.33 |  |
| CGGCCG | 49642.00 | 0.33 |  |
| CACGTG | 32596.00 | 0.35 |  |
| GAGCCC | 30911.00 | 0.43 |  |
| GAGACC | 28102.00 | 0.44 |  |
| CCGCGG | 108914.00 | 0.46 |  |
| AGCGCT | 141580.00 | 0.46 |  |
| CTCGAG | 30884.00 | 0.49 |  |
| GCATGC | 105144.00 | 0.52 |  |

## k = 8

Most frequent:

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| CGCCAGCG | 127600.00 | 1.01 | REP palindrome |
| CCAGCGCC | 120310.00 | 1.04 |  |
| CGCCAGCA | 112820.00 | 1.03 |  |
| CCGCCAGC | 108080.00 | 1.02 |  |
| CAGCGCCA | 102110.00 | 1.03 |  |
| GCCAGCGC | 101801.00 | 0.98 |  |
| GCGCCAGC | 100271.00 | 1.01 | REP palindrome |
| GCTGGCGA | 89752.00 | 1.01 |  |
| CTGGCGCA | 89380.00 | 1.04 |  |
| CTGGCGGC | 88018.00 | 0.99 |  |
| CCACCAGC | 83489.00 | 1.16 | Chi recombination site |
| CTTCCAGC | 81255.00 | 1.09 |  |

Rarest:

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| CCTAGGAC | 48.00 | 0.55 |  |
| TCCTAGGA | 64.00 | 0.88 |  |
| CCTCCTAG | 72.00 | 0.35 |  |
| CCTAGGCC | 83.00 | 0.55 |  |
| CCCTAGAC | 85.00 | 0.63 |  |
| CCCTAGGC | 109.00 | 0.38 |  |
| CTACTAGA | 109.00 | 0.48 |  |
| CCTAGAGG | 110.00 | 0.77 |  |
| CTAGACTC | 111.00 | 0.57 |  |
| CCTAGGCA | 112.00 | 0.44 |  |
| CCTAGTAG | 115.00 | 0.53 |  |
| CTAGGACA | 116.00 | 0.63 |  |

Most over-represented (observed / Markov expected):

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| CTAGTCTA | 535.00 | 2.91 |  |
| CTAGACTA | 279.00 | 2.57 |  |
| CTAGGAGC | 655.00 | 2.54 |  |
| GACTAGTC | 1334.00 | 2.49 |  |
| CCCCTAGG | 714.00 | 2.32 |  |
| CCTACTAG | 524.00 | 2.27 |  |
| CCGGCCTA | 10791.00 | 2.27 | REP palindrome |
| CCTAGTAC | 873.00 | 2.24 |  |
| CCTAGGCG | 575.00 | 2.17 |  |
| CTAGGGTC | 329.00 | 2.14 |  |
| GGTCCCTA | 1614.00 | 2.10 |  |
| TACTAGGA | 842.00 | 2.09 |  |

Most under-represented:

| word | count | obs_over_exp | known_element |
|---|---|---|---|
| TAGGCCTA | 506.00 | 0.19 |  |
| TAGGCCGA | 1483.00 | 0.30 |  |
| AAGGCCTA | 1263.00 | 0.34 |  |
| CCTCCTAG | 72.00 | 0.35 |  |
| AACTAGTC | 294.00 | 0.36 |  |
| GGGGCCCC | 254.00 | 0.37 |  |
| ACCCCTAG | 151.00 | 0.37 |  |
| CCCTAGGC | 109.00 | 0.38 |  |
| CGGGACCC | 394.00 | 0.41 |  |
| CTAGACGC | 169.00 | 0.43 |  |
| AGACTAGA | 169.00 | 0.44 |  |
| CCTAGGCA | 112.00 | 0.44 |  |
