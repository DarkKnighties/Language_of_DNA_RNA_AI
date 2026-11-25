# Methodology

## 1. Study framing

The project investigates computational representations of biological nucleotide sequences and their potential use in machine learning. The initial operational task is a genome-level comparison using BacSPaD pathogenicity labels.

The current pilot is *Escherichia coli* with two labels:

- HP: human-pathogenic
- NHP: non-human-pathogenic

The project has not yet fixed a final scientific hypothesis or chosen between supervised prediction, unsupervised structure discovery, or a combined design. These should be decided before interpreting model results.

## 2. Data source and unit of analysis

The supplied project identifies `data/raw/bacspad/Genomes_labeled.csv` as the metadata source. The audit records 6,039 rows and 89 columns.

The practical unit used by the pilot-selection script is one metadata row/genome record. A selected genome may contain multiple FASTA records (for example, multiple contigs or replicons). Therefore, the relationship between a manifest row, an assembly accession, and the FASTA records must be preserved.

The canonical citation and redistribution terms for the exact BacSPaD release should be added before public release.

## 3. Initial metadata audit

The audit script calculates:

- label counts and percentages;
- number of unique species, genera, and families;
- missingness by column;
- species-by-label and genus-by-label contingency tables;
- taxa containing both HP and NHP labels;
- descriptive GC-content and genome-length statistics.

Numeric-looking metadata fields are converted in working columns. Raw values are not overwritten.

The audit is descriptive. No statistical significance tests, causal conclusions, or predictive claims are made by this stage.

## 4. Pilot sampling

The pilot selection procedure is:

1. Filter `species` to `Escherichia coli` (case-insensitive after stripping whitespace).
2. Normalize the label values.
3. Keep only HP and NHP.
4. Randomly sample 50 rows per class.
5. Use random seed 42 for reproducibility.
6. Shuffle the combined 100 rows.
7. assign `ECOLI_001`–`ECOLI_100` identifiers.

This creates a balanced pilot. It changes the class proportions relative to the source population and should not be used to estimate real-world prevalence.

A stronger follow-up design should inspect and, where possible, control for strain/lineage, source metadata, assembly quality, and duplicate or near-duplicate genomes.

## 5. Genome acquisition

Selected rows are split by availability of `assembly_accession`:

- rows with an assembly accession are written to `assembly_accessions.txt`;
- rows without one are written to `genbank_fallback.csv`.

The supplied snapshot shows 92 assembly-accession genomes and 8 fallback genomes.

The fallback script uses NCBI Entrez `efetch` against `nuccore` and parses FASTA with Biopython. The exact assembly-download command, NCBI Datasets version, retrieval date, and checksum validation procedure should be captured in a future acquisition log.

## 6. Sequence quality control

For each FASTA file, the audit records:

- number of FASTA records;
- total number of bases;
- GC percentage;
- count of characters outside A/C/G/T;
- per-symbol counts for non-ACGT characters.

The current GC calculation is:

\[
GC\% = 100 \times \frac{G+C}{A+T+G+C}
\]

Ambiguous bases are excluded from the denominator. The script's `invalid_bases` name means “non-ACGT symbols” rather than “confirmed sequencing errors.”

A future QC policy should define:
- acceptable ambiguous-base fraction;
- treatment of long runs of `N`;
- minimum/maximum genome length;
- contamination/completeness thresholds, if used;
- whether assemblies with high ambiguity are excluded, masked, or retained;
- duplicate/near-duplicate detection.

## 7. K-mer tokenization

For a DNA sequence \(S=s_1s_2\ldots s_n\), a k-mer is a contiguous substring of length \(k\).

The number of overlapping k-mers in a canonical segment of length \(n\) is:

\[
\max(0,n-k+1)
\]

The current script uses \(k \in \{3,4,6\}\).

The sequence is split at every non-ACGT character before tokenization. K-mers are generated separately within each FASTA record and each canonical segment. This prevents k-mers from crossing ambiguity positions or FASTA record boundaries.

The current outputs are space-separated token strings. They are not yet numeric vectors.

## 8. Future feature representations

These are candidates for future work, not completed project outputs:

### 8.1 Count vectors

For a fixed \(k\), count each possible k-mer in each genome. For DNA, there are \(4^k\) possible canonical k-mers:

- 3-mer: 64 possible features;
- 4-mer: 256 possible features;
- 6-mer: 4,096 possible features.

### 8.2 Frequency normalization

Normalize counts by the number of valid k-mer windows or another explicitly chosen denominator. This helps reduce direct dependence on genome length, but does not remove all compositional effects.

### 8.3 TF-IDF

Treat each genome as a document and each k-mer as a token. TF-IDF can down-weight k-mers common across nearly all genomes. Its suitability should be compared empirically with simple frequency features.

### 8.4 Embeddings

Learned k-mer embeddings or pretrained biological sequence models may be considered later. They should not be introduced before a simple, interpretable baseline is established.

## 9. Evaluation design principles

If supervised prediction is pursued:

- use metrics robust to class imbalance (balanced accuracy, macro-F1, per-class precision/recall, AUROC and especially AUPRC where appropriate);
- establish simple baselines;
- avoid leakage from duplicate/near-duplicate genomes;
- consider grouped splits by strain, lineage, or phylogenetic cluster;
- perform feature selection only within training folds;
- report uncertainty and variability, not just one score.

If unsupervised discovery is pursued:

- fit representations without using pathogenicity labels;
- evaluate cluster stability;
- compare clusters with labels only after clustering;
- quantify association with taxonomy, GC content, genome length, and assembly quality;
- avoid treating visual separation in a 2D embedding as proof of biologically meaningful clusters.

## 10. Interpretation

Any discovered sequence patterns must be checked against plausible confounders and, where possible, external biological knowledge. A predictive k-mer is not automatically a virulence factor, causal motif, or functional element.

The project should distinguish:
1. predictive association;
2. statistical enrichment;
3. biological plausibility;
4. experimentally validated function.

The current project has not reached these interpretation stages.


---

## 11. Experiment 1: genome-level window-based classification (current)

### 11.1 Dataset and split

The current supervised experiment uses 100 *E. coli* genomes selected from the BacSPaD-labelled collection: 50 HP and 50 NHP. The labels retain the source dataset's meanings: HP means human-pathogenic and NHP means non-human-pathogenic. They should not be generalized to every possible definition of pathogenicity.

The project uses an 80/20 genome-level split:

- Development/training partition: 80 genomes (40 HP, 40 NHP).
- Held-out test partition: 20 genomes (10 HP, 10 NHP).

The split manifests are `data/metadata/ecoli/experiment_1/train_manifest.csv` and `test_manifest.csv`. The held-out test partition is not used for model fitting, cross-validation, representation selection, or hyperparameter decisions.

### 11.2 Windowing policy

Each FASTA contig is partitioned independently into non-overlapping windows of 100,000 bp. Windows never cross contig boundaries. Incomplete terminal fragments are not included in the first experiment's feature matrices; their lengths are recorded in the window inventory.

Ambiguous symbols remain in their original coordinate positions. Any k-mer spanning a non-ACGT symbol is excluded. A window with no valid k-mers is retained in the complete extraction output but excluded from the ML-ready k-mer matrix.

The current inventory contains:

| Partition | Genomes | Complete windows | ML-ready k-mer windows |
|---|---:|---:|---:|
| Train | 80 | 4,048 | 4,037 |
| Test | 20 | 1,029 | 1,029 |

The 11 training windows excluded from the ML-ready k-mer matrices have zero valid k-mers; all 11 belong to NHP genomes. This is a potential selection artefact and must be considered when interpreting the current model results. The composition baseline was generated with the same usable-window policy and therefore contains 4,037 training windows and 1,029 test windows.

### 11.3 K-mer feature representation

The current k-mer experiment uses k = 3, 4, and 6. Reverse-complement canonicalization maps each k-mer and its reverse complement to the same feature. The resulting feature dimensions are:

| k | Canonical features |
|---:|---:|
| 3 | 32 |
| 4 | 136 |
| 6 | 2,080 |

Feature values are normalized frequencies rather than raw counts. Metadata such as `sample_id`, `window_id`, `valid_kmer_count`, and coordinates are retained for grouping and auditing but are not model inputs.

### 11.4 Weak supervision and independent unit

Each window inherits the HP/NHP label of its parent genome. This is weak supervision: an inherited genome label does not imply that every 100 kb window contains a pathogenicity-associated element.

The independent biological sample is the genome, not the window. Windows from one genome must never be split between training and validation. Training windows are weighted so each genome contributes equal total sample weight, compensating for differences in the number of usable windows per genome.

Predictions are aggregated by taking the mean window score for each genome. Primary cross-validation metrics are calculated on the resulting genome-level predictions.

### 11.5 Cross-validation and baseline models

The 80 development genomes are assigned to five genome-level folds. Each validation fold contains 8 HP and 8 NHP genomes; the remaining 64 genomes are used for training in that fold. Fold assignments are stored in `data/metadata/ecoli/experiment_1/cv_folds.csv`.

The first baseline comparison uses:
- Logistic Regression;
- Linear SVM;
- Random Forest.

The k-mer models are evaluated separately for 3-mer, 4-mer, and 6-mer features. A nucleotide-composition control uses A, C, G, and T frequencies plus ambiguous-base fraction. For this control, A/C/G/T frequencies are calculated among valid canonical bases, while ambiguous-base fraction uses the full window length.

### 11.6 Current cross-validation results

The following are development-set cross-validation results, not held-out test results:

| Representation | Model | Accuracy | F1 | ROC-AUC |
|---|---|---:|---:|---:|
| 3-mer | Logistic Regression | 0.5750 | 0.5641 | 0.5594 |
| 3-mer | Linear SVM | 0.5875 | 0.5714 | 0.5606 |
| 3-mer | Random Forest | 0.6250 | 0.6154 | 0.6806 |
| 4-mer | Logistic Regression | 0.6500 | 0.6667 | 0.6325 |
| 4-mer | Linear SVM | 0.6625 | 0.6824 | 0.6312 |
| 4-mer | Random Forest | 0.6375 | 0.6329 | 0.6856 |
| 6-mer | Logistic Regression | 0.7000 | 0.7209 | 0.7875 |
| 6-mer | Linear SVM | 0.6750 | 0.6977 | 0.7750 |
| 6-mer | Random Forest | 0.6500 | 0.6667 | 0.6775 |
| Composition | Logistic Regression | 0.5750 | 0.6909 | 0.5563 |
| Composition | Linear SVM | 0.5750 | 0.6909 | 0.5669 |
| Composition | Random Forest | 0.5750 | 0.6667 | 0.5637 |

The best observed configuration is 6-mer Logistic Regression (ROC-AUC 0.7875). The composition models have substantially lower ROC-AUC (0.5563–0.5669). The composition models' high recall at the default threshold should not be confused with strong discrimination; their precision and ROC-AUC remain low.

### 11.7 Bootstrap uncertainty analysis

A stratified genome-level bootstrap with 2,000 resamples was applied to the out-of-fold predictions. Approximate 95% percentile intervals were:

| Model | ROC-AUC | 95% bootstrap interval |
|---|---:|---:|
| 6-mer Logistic Regression | 0.785 | [0.684, 0.882] |
| 6-mer Linear SVM | 0.774 | [0.666, 0.874] |
| Composition Logistic Regression | 0.556 | [0.426, 0.681] |
| Composition Linear SVM | 0.568 | [0.437, 0.688] |
| Composition Random Forest | 0.564 | [0.432, 0.688] |

Paired bootstrap differences in ROC-AUC between 6-mer Logistic Regression and composition were:
- versus composition Logistic Regression: 0.231, 95% interval [0.108, 0.355];
- versus composition Linear SVM: 0.219, 95% interval [0.096, 0.352].

These intervals resample the existing out-of-fold predictions. They do not account fully for variation from drawing a different training cohort, and they do not address phylogenetic leakage or confounding. They are evidence of separation in this particular development sample, not proof of generalization or biological mechanism.

### 11.8 Interpretation limits and current concern

A random genome-level split prevents windows from the same genome appearing in both training and validation. It does not prevent closely related genomes or members of the same phylogenetic lineage from appearing on both sides of a fold.

Consequently, the current models may exploit lineage-specific sequence signatures correlated with the labels. The inherited window labels also introduce weak-supervision noise. In addition, the 11 all-ambiguous training windows excluded from the ML-ready matrices are all NHP, creating a class-associated exclusion pattern that must be examined.

The current result supports the limited statement that 6-mer frequency features discriminate the HP/NHP labels better than the five-feature nucleotide-composition baseline under the current random genome-level cross-validation design. It does not establish that the model has learned pathogenicity mechanisms, virulence motifs, or a general DNA grammar.

The next methodological priority is label-blind genome relatedness analysis and phylogeny-aware validation (for example, using ANI or a suitable genome-distance approximation). Entire relatedness clusters should be assigned to folds together. Model performance under that design should be compared with the current random genome-level CV before increasing k or introducing neural models.

