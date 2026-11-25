# Nearest neighbours (cosine)

## Codon text (in-frame genes)

| codon | aa | nearest |
|---|---|---|
| AAA | K | AAG (K, 0.50), GAA (E, 0.35), AGG (R, 0.33) |
| AAC | N | GAC (D, 0.65), TAC (Y, 0.45), AGC (S, 0.43) |
| AAG | K | AAA (K, 0.50), GAG (E, 0.48), AAT (N, 0.33) |
| AAT | N | GAT (D, 0.46), AAG (K, 0.33), AGA (R, 0.33) |
| ACA | T | ATA (I, 0.65), TCA (S, 0.62), ACG (T, 0.44) |
| ACC | T | AAC (N, 0.35), ACT (T, 0.33), AGC (S, 0.32) |
| ACG | T | ACA (T, 0.44), TCG (S, 0.41), ATG (M, 0.26) |
| ACT | T | GCT (A, 0.59), TCT (S, 0.48), GTT (V, 0.38) |
| AGA | R | AGG (R, 0.76), ATA (I, 0.61), ACA (T, 0.42) |
| AGC | S | AGT (S, 0.67), TGG (W, 0.49), AAC (N, 0.43) |
| AGG | R | AGA (R, 0.76), CGG (R, 0.38), ATA (I, 0.35) |
| AGT | S | AGC (S, 0.67), AGA (R, 0.37), TGG (W, 0.34) |
| ATA | I | ACA (T, 0.65), AGA (R, 0.61), TCA (S, 0.49) |
| ATC | I | TAC (Y, 0.42), AAC (N, 0.39), TTC (F, 0.36) |
| ATT | I | TTT (F, 0.55), GTT (V, 0.44), GTG (V, 0.37) |
| CAA | Q | CTA (L, 0.60), CGA (R, 0.47), TTG (L, 0.32) |
| CAC | H | TAC (Y, 0.56), TTC (F, 0.41), CAT (H, 0.40) |
| CAG | Q | CGT (R, 0.39), CGC (R, 0.36), CGG (R, 0.30) |
| CAT | H | CAC (H, 0.40), TAT (Y, 0.34), CGT (R, 0.32) |
| CCA | P | CCG (P, 0.52), CTA (L, 0.45), ACA (T, 0.39) |
| CCC | P | CCT (P, 0.61), CTC (L, 0.25), GTC (V, 0.25) |
| CCG | P | CCA (P, 0.52), CGC (R, 0.36), CTG (L, 0.29) |
| CCT | P | CCC (P, 0.61), TCT (S, 0.48), GCT (A, 0.47) |
| CGA | R | CGG (R, 0.60), CAA (Q, 0.47), CTA (L, 0.38) |
| CGC | R | CGT (R, 0.64), AGC (S, 0.36), CCG (P, 0.36) |
| CGG | R | CGA (R, 0.60), AGG (R, 0.38), CAG (Q, 0.30) |
| CGT | R | CGC (R, 0.64), CAG (Q, 0.39), CAT (H, 0.32) |
| CTA | L | CAA (Q, 0.60), TTA (L, 0.52), CCA (P, 0.45) |
| CTC | L | CTT (L, 0.40), GTC (V, 0.36), ACC (T, 0.26) |
| CTG | L | GTG (V, 0.35), ATG (M, 0.33), CAG (Q, 0.30) |
| CTT | L | GTT (V, 0.46), CTC (L, 0.40), CCT (P, 0.37) |
| GAA | E | GAC (D, 0.35), AAA (K, 0.35), GAT (D, 0.31) |
| GAC | D | AAC (N, 0.65), TAC (Y, 0.57), TTC (F, 0.45) |
| GAG | E | AAG (K, 0.48), GAA (E, 0.30), CGT (R, 0.27) |
| GAT | D | AAT (N, 0.46), GAC (D, 0.38), GAA (E, 0.31) |
| GCA | A | GTA (V, 0.57), GCG (A, 0.50), ACA (T, 0.30) |
| GCC | A | GTC (V, 0.31), ACC (T, 0.29), CCC (P, 0.21) |
| GCG | A | GCA (A, 0.50), GTG (V, 0.48), GGG (G, 0.45) |
| GCT | A | ACT (T, 0.59), GTT (V, 0.56), TCT (S, 0.56) |
| GGA | G | TCA (S, 0.47), TTA (L, 0.35), ATA (I, 0.31) |
| GGC | G | GGT (G, 0.45), GTC (V, 0.39), GTG (V, 0.31) |
| GGG | G | GCG (A, 0.45), TCG (S, 0.33), CGA (R, 0.29) |
| GGT | G | GGC (G, 0.45), ACT (T, 0.35), TCT (S, 0.34) |
| GTA | V | GCA (A, 0.57), CTA (L, 0.37), GTG (V, 0.35) |
| GTC | V | GGC (G, 0.39), CTC (L, 0.36), ATC (I, 0.34) |
| GTG | V | GCG (A, 0.48), ATG (M, 0.46), ATT (I, 0.37) |
| GTT | V | GCT (A, 0.56), CTT (L, 0.46), ATT (I, 0.44) |
| TAC | Y | GAC (D, 0.57), CAC (H, 0.56), TTC (F, 0.55) |
| TAT | Y | TAC (Y, 0.53), CAT (H, 0.34), TCT (S, 0.24) |
| TCA | S | ACA (T, 0.62), ATA (I, 0.49), GGA (G, 0.47) |
| TCC | S | TCT (S, 0.43), GGC (G, 0.30), TAC (Y, 0.30) |
| TCG | S | TTG (L, 0.49), TCA (S, 0.46), ACG (T, 0.41) |
| TCT | S | GCT (A, 0.56), CCT (P, 0.48), ACT (T, 0.48) |
| TGC | C | TGT (C, 0.80), CAC (H, 0.32), CAT (H, 0.28) |
| TGT | C | TGC (C, 0.80), TCT (S, 0.29), TCC (S, 0.24) |
| TTA | L | TTG (L, 0.61), CTA (L, 0.52), ACA (T, 0.36) |
| TTC | F | TAC (Y, 0.55), GAC (D, 0.45), CAC (H, 0.41) |
| TTG | L | TTA (L, 0.61), TCG (S, 0.49), CTA (L, 0.42) |
| TTT | F | ATT (I, 0.55), TGT (C, 0.23), TTC (F, 0.21) |

## genome text k=6

| word | nearest |
|---|---|
| GATCGC | GATCGT (0.76), GATCTT (0.74), GATCCA (0.72), CATCGC (0.71), GCAGAT (0.70) |
| GGATGC | TTATCC (0.68), TGATGC (0.61), GGATGT (0.61), GGCCTA (0.61), GGAAAC (0.58) |
| GCGGCG | GCGGCA (0.69), GTGGCG (0.64), GCGGTG (0.64), GCGGTA (0.63), CCGGAT (0.63) |
| GTTCGA | CTTCGA (0.77), GTTCAA (0.77), GATCGA (0.76), GCTCGA (0.72), CGTCAA (0.71) |
| TTCGAA | TTCGAT (0.66), TTCAAA (0.59), ATCGAT (0.56), GATTTC (0.56), ATCGAA (0.55) |
| CTGGTG | GTGCTG (0.81), CTGCTG (0.78), GCGCTG (0.77), GTGGTG (0.76), CTGGCG (0.76) |
| TATAAT | TATATT (0.77), TATAAA (0.76), ATTTAT (0.75), TATAGT (0.75), TATATA (0.74) |
| AGGAGG | AGGAGA (0.68), AGGATG (0.63), AGGGAC (0.63), AGTTAC (0.61), AGGCAG (0.61) |
| TTGACA | TTAAGA (0.69), CTAAAG (0.68), TTAACT (0.68), TCATTA (0.68), CTAAAC (0.65) |

## genome text k=4

| word | nearest |
|---|---|
| GATC | GTTC (0.84), GAAC (0.84), GTAC (0.84), CATC (0.81), GATG (0.81) |
| CTAG | CTAA (0.82), TTAG (0.80), TTAA (0.75), CTAT (0.75), CTTA (0.74) |
| GCGC | GCAC (0.89), GTGC (0.88), GAAC (0.84), ACGC (0.83), GCGT (0.82) |
| TTAA | TCAA (0.86), TTGA (0.86), TTAG (0.84), TTAT (0.84), TAAT (0.84) |
| AGGA | AGGT (0.82), TGGA (0.82), AGAA (0.81), AGGG (0.80), CGGA (0.78) |
