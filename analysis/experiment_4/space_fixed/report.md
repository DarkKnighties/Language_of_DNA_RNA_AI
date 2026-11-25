# Experiment 4 - Step 06: the sequence space

Neighbour agreement uses k = 5 nearest neighbours in the full (standardised) space. Lift = agreement / chance; 1 means no clustering by that attribute.

## A. Genome space: what do genomes cluster by?

| representation | label (HP/NHP) | phylogroup | project |
|---|---|---|---|
| 6-mer frequencies | 1.236 | 3.655 | 1.831 |
| TF-IDF of 8-mers | 1.224 | 4.219 | 1.991 |
| mean word2vec (6-mers) | 1.123 | 1.995 | 1.592 |

Raw agreement and chance levels: `disease_neighbours.csv`.

## B. Window space: where do real and shuffled windows separate?

Neighbour agreement 0.5 = the space does not separate real from shuffled.

| task | space | dims | neighbour_agreement | chance |
|---|---|---|---|---|
| real_vs_penta | input: 6-mer counts | 2080 | 0.498 | 0.500 |
| real_vs_penta | mean word2vec (6-mers) | 64 | 0.499 | 0.500 |
| real_vs_penta | learned: CNN | 128 | 0.745 | 0.500 |
| real_vs_penta | learned: transformer (kmer) | 128 | 0.510 | 0.500 |
| real_vs_penta | learned: transformer (nt) | 128 | 0.508 | 0.500 |
| real_vs_penta | learned: transformer (conv) | 128 | 0.521 | 0.500 |

Figures: `disease_space_*.png`, `shuffle_space_*.png`. 
