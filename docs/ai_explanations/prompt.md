# Prompt for AI-generated explanations (brief Task 6)

Paste everything below the line into each AI tool, in a NEW chat, with no files attached.
Save the full answer verbatim as `answers/<tool>.md` (e.g. chatgpt.md, gemini.md, claude.md, copilot.md).
Record the tool name and model version shown in the app, and the date.

---

I am analysing bacterial genome sequences with machine learning, treating DNA as text over a 4-letter alphabet. Below are observations from my experiments. All numbers are measured; nothing is hypothetical. Words are DNA k-mers. ROC-AUC 0.5 means chance.

For EACH numbered observation, please give:
1. Your best explanation of what produces the pattern.
2. Your confidence (low / medium / high) and why.
3. At least one alternative explanation.
4. A concrete computational test, using only genome sequences and standard tools, that would distinguish your explanation from the alternative.

Finally, answer in 3-5 sentences: "If DNA is a four-letter language, what did these models learn about its grammar, vocabulary and context, and what did they NOT learn?"

Please do not search the web; answer from your own knowledge.

### Observation 1: Classifying genomes by label

100 genomes of one bacterial species, 50 labelled 'human-pathogenic' (HP) and 50 'non-pathogenic' (NHP), collected from a public database. Each genome was described by the frequencies of its 2,080 canonical 6-letter words and a logistic regression predicted the label. Genome-level ROC-AUC:

| How the genomes were split for testing | AUC |
|---|---|
| Random genome folds | 0.79 |
| Whole submitting projects (BioProjects) held out | 0.72 |
| Phylogenetic group held out | 0.72 |
| Phylogenetic group held out AND genomes from the same submitting projects removed from training | 0.49 |
| Same number of genomes removed from training, chosen at random (control) | 0.61-0.65 |

Also: no BioProject in the database contains both HP and NHP genomes of this species. Within one label, 6-letter words identify the submitting project with AUC 0.86-0.98.

### Observation 2: Real DNA vs shuffled DNA

Random 200 bp windows of real genome were compared with shuffled copies of themselves. A 'k-let shuffle' keeps the count of every word of length k exactly and randomises everything else. Test ROC-AUC (20 held-out genomes):

| Shuffle keeps all words up to length | Logistic regression on 6-letter word counts | 1D convolutional network on raw sequence |
|---|---|---|
| 3 | 0.935 | 0.964 |
| 4 | 0.826 | 0.934 |
| 5 | 0.608 | 0.913 |

### Observation 3: Which features close the gap

Against the 5-letter shuffle (200 bp), feature sets for a logistic regression scored:

| Features | AUC |
|---|---|
| 6-letter words, strands merged | 0.608 |
| 8-letter words, strand-specific (65,536 features) | 0.628 |
| Words of length 1-4, counted separately at window positions 0, 1, 2 modulo 3, the three counts sorted (1,020 features) | 0.882 |
| Convolutional network | 0.913 |

### Observation 4: Two kinds of region

Windows were drawn only from inside regions predicted by a gene finder, or only from the stretches between them. Test AUC against the 4-letter shuffle:

| Region | Window | 6-letter words | strand-specific 8-letter words | position-mod-3 features | CNN |
|---|---|---|---|---|---|
| Inside | 100 bp | 0.716 | 0.694 | 0.849 | 0.907 |
| Inside | 200 bp | 0.856 | 0.851 | 0.965 | 0.965 |
| Between | 100 bp | 0.680 | 0.774 | 0.530 | 0.813 |
| Between | 200 bp | 0.778 | 0.892 | 0.562 | 0.905 |

### Observation 5: Over-represented words between the regions

The 8-letter words (merged with reverse complement) most over-represented in real 200 bp windows from between the predicted regions, relative to 4-letter shuffles of the same windows (real / shuffled count):

GATGCGGC 824/182, CCGCATCC 805/150, ATGCGGCG 773/164, CTGAGCTA 691/111, ATTCGAAC 516/99, AGGTTCGA 489/89, GGATTCGA 480/108, TCTACCAA 379/76, GCTCTACC 318/66, CCGACCTA 217/42, GCGCTAGC 145/32, ACTCGGAC 68/9.

Inside the predicted regions the strongest enrichment is weaker (log2 2.0 vs 2.9) and spread over many rare words.

### Observation 6: Word embeddings of 3-letter words

word2vec (skip-gram, window 5) was trained on separate corpora of 3-letter words: 'codon text' = predicted genes read from their start in steps of 3; 'shuffled within gene' = the same words shuffled inside each gene; 'shuffled across genes' = the same words shuffled across all genes; 'genome text k=3' = random genome windows cut into 3-letter words at every offset. Pairs of 3-letter words were grouped using the standard genetic code (same amino acid vs others). Cosines are computed after subtracting the mean vector.

| Corpus | mean cosine, same-amino-acid pairs | mean cosine, other pairs | AUC | nearest neighbour codes the same amino acid |
|---|---|---|---|---|
| codon text | 0.18 | -0.02 | 0.72 | 0.44 (chance 0.05) |
| control: shuffled within gene | 0.15 | -0.02 | 0.62 | 0.20 (chance 0.05) |
| control: shuffled across genes | -0.04 | -0.01 | 0.46 | 0.02 (chance 0.05) |
| genome text k=3 | 0.22 | -0.03 | 0.79 | 0.34 (chance 0.05) |

### Observation 7: Predictability of the next letter

Conditional entropy of the next letter given the previous letters (bits; 2 = random), median over 80 genomes: 0 letters: 2.000, 1 letters: 1.982, 2 letters: 1.964, 3 letters: 1.952, 4 letters: 1.945, 5 letters: 1.938, 6 letters: 1.933, 7 letters: 1.927

### Observation 8: Surprising 4-letter words

Observed / expected counts of 4-letter words (both strands, 80 genomes), where 'expected' comes from a Markov model that knows every 3-letter word count.

Most under-represented: CTAG 0.29, GGCC 0.57, CCAA 0.67, CAAG 0.68, CCTA 0.70, TATA 0.70, GGAC 0.73, CTTA 0.77

Most over-represented: CTAC 1.36, CTTC 1.33, CGCC 1.25, CATC 1.23, AATA 1.23, CCAG 1.22, CACC 1.21, GCAA 1.20

### Observation 9: Transformers vs convolution

Same real-vs-shuffled task, 200 bp windows, same training protocol. Test AUC:

| model            |   real_vs_penta |   real_vs_tetra |   real_vs_tri |
|:-----------------|----------------:|----------------:|--------------:|
| 6-mer LR (Exp 3) |           0.608 |           0.826 |         0.935 |
| CNN (Exp 3)      |           0.913 |           0.934 |         0.964 |
| transformer_kmer |           0.603 |           0.836 |         0.940 |
| transformer_nt   |           0.492 |           0.497 |         0.502 |

transformer_nt reads one nucleotide per token; transformer_kmer reads overlapping 6-letter words.

### Observation 10: Other species

Models trained only on the first species (real vs shuffled, 200 bp), applied unchanged to other genomes (gc = GC content). AUC:

| genome                    |    gc |   real_vs_penta 6-mer LR |   real_vs_penta CNN |   real_vs_penta transformer (kmer) |   real_vs_penta transformer (nt) |   real_vs_tetra 6-mer LR |   real_vs_tetra CNN |   real_vs_tetra transformer (kmer) |   real_vs_tetra transformer (nt) |
|:--------------------------|------:|-------------------------:|--------------------:|-----------------------------------:|---------------------------------:|-------------------------:|--------------------:|-----------------------------------:|---------------------------------:|
| Bacillus                  | 0.435 |                    0.536 |               0.817 |                              0.550 |                            0.490 |                    0.571 |               0.822 |                              0.553 |                            0.504 |
| E. coli (20 test genomes) | 0.506 |                    0.607 |               0.913 |                              0.603 |                            0.492 |                    0.824 |               0.934 |                              0.836 |                            0.497 |
| Klebsiella                | 0.571 |                    0.547 |               0.929 |                              0.533 |                            0.493 |                    0.684 |               0.937 |                              0.695 |                            0.507 |
| Mycobacterium             | 0.656 |                    0.519 |               0.940 |                              0.506 |                            0.501 |                    0.622 |               0.943 |                              0.626 |                            0.499 |
| Pseudomonas               | 0.666 |                    0.552 |               0.971 |                              0.551 |                            0.510 |                    0.689 |               0.977 |                              0.735 |                            0.511 |
| Salmonella                | 0.522 |                    0.582 |               0.922 |                              0.580 |                            0.486 |                    0.773 |               0.952 |                              0.777 |                            0.484 |
| Staphylococcus            | 0.329 |                    0.507 |               0.728 |                              0.502 |                            0.510 |                    0.530 |               0.747 |                              0.545 |                            0.500 |

### Observation 11: Words the HP/NHP classifier relies on

Top words by logistic-regression coefficient, with 'within-class project R2': the share of variation among genomes of the SAME label explained by the submitting project.

| word   | pushes_toward   |   freq_HP |   freq_NHP |   within_class_project_R2 |
|:-------|:----------------|----------:|-----------:|--------------------------:|
| AACATG | HP              |  0.000487 |   0.000483 |                     0.55  |
| AGGAAG | HP              |  0.000496 |   0.00049  |                     0.672 |
| AGGCAA | HP              |  0.00055  |   0.000549 |                     0.679 |
| GGAAGA | HP              |  0.000744 |   0.00074  |                     0.571 |
| CTAGAG | HP              |  1.62e-05 |   1.54e-05 |                     0.529 |
| CAGGCA | HP              |  0.000915 |   0.000908 |                     0.703 |
| AATCCT | HP              |  0.000388 |   0.000383 |                     0.664 |
| CCCCAG | HP              |  0.000472 |   0.000468 |                     0.452 |
| CCAGGA | HP              |  0.000528 |   0.000522 |                     0.296 |
| CCTTAG | HP              |  9.95e-05 |   9.9e-05  |                     0.607 |
| AGAGAC | HP              |  0.000194 |   0.000191 |                     0.643 |
| ATTGGA | HP              |  0.000135 |   0.000134 |                     0.52  |
