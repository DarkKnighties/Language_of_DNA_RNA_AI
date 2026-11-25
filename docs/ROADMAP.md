# Roadmap and Verification Checklist

This roadmap separates pipeline verification from new research. Do not begin large model experiments until the input data and representations are reproducible.

## Phase 0 — Repository and documentation

- [x] Initialize Git repository.
- [x] Create GitHub remote and push initial commit.
- [x] Exclude large genome FASTAs and raw source dataset from Git.
- [ ] Add and review project documentation.
- [ ] Add exact source citations and dataset license/terms.
- [ ] Add tested dependency specification.
- [ ] Verify no personal email, API key, token, or other secret is committed.

## Phase 1 — Reconstruct and validate data

- [ ] Confirm the canonical BacSPaD release and checksum.
- [ ] Record source URL, retrieval date, license, and citation.
- [ ] Decide one canonical location for the E. coli manifest; remove or explain duplicate copies.
- [ ] Verify 100 unique pilot IDs and exactly 50 HP / 50 NHP.
- [ ] Verify every manifest row maps to exactly one intended genome FASTA.
- [ ] Verify 92 assembly + 8 fallback files against the manifest, not only hardcoded counts.
- [ ] Verify NCBI assembly metadata and FASTA checksums.
- [ ] Confirm that fallback accession lists are complete and retrieval is reproducible.
- [ ] Re-run sequence QC from the current directory layout.
- [ ] Inspect genomes with high ambiguous-base fractions, especially assemblies dominated by `N`.
- [ ] Decide and document a QC inclusion/exclusion policy.
- [ ] Fix audit path handling so generated paths always match the current repository structure.

## Phase 2 — Make the representation stage robust

- [ ] Run `prepare_midsem_dataset.py` on the verified 100-genome collection.
- [ ] Validate that output has 100 rows and expected IDs/labels.
- [ ] Preserve FASTA record/contig boundaries in the stored sequence representation.
- [ ] Add per-genome valid-base and valid-window counts.
- [ ] Validate k-mer counts against small hand-calculated examples.
- [ ] Ensure ambiguous regions do not generate cross-boundary k-mers.
- [ ] Decide whether the primary representation is raw counts, normalized frequencies, TF-IDF, or a comparison of several.
- [ ] Store numerical feature matrices in a reproducible format (CSV for small matrices, sparse format for larger ones).

## Phase 3 — Exploratory analysis

- [ ] Compare 3-, 4-, and 6-mer composition.
- [ ] Inspect feature distributions and highly prevalent/rare k-mers.
- [ ] Check correlations with GC content and genome length.
- [ ] Use PCA as an initial linear visualization.
- [ ] Consider UMAP/t-SNE only as exploratory visualization, not validation.
- [ ] Compare unsupervised clusters with taxonomy and pathogenicity labels after fitting.
- [ ] Assess cluster stability and sensitivity to preprocessing.

## Phase 4 — Define the scientific experiment

Choose and state a primary question before model tuning. Possible directions:

### Option A: Supervised prediction
Can k-mer representations distinguish HP and NHP *E. coli* genomes under evaluation splits that control for relatedness?

### Option B: Unsupervised structure discovery
Do k-mer representations reveal stable genomic structure, and how much of that structure is explained by taxonomy, GC composition, genome length, or pathogenicity labels?

### Option C: Comparative representation study
How do k-mer count/frequency, TF-IDF, and embedding-based representations differ in their ability to capture genomic similarity and support downstream tasks?

These are candidate directions, not decisions already made.

## Phase 5 — Baselines and evaluation

- [ ] Establish majority-class and simple composition baselines.
- [ ] Train Logistic Regression and linear SVM as interpretable baselines.
- [ ] Compare with Random Forest or gradient-boosted trees only after baseline validation.
- [ ] Use grouped/phylogeny-aware splits where feasible.
- [ ] Keep all preprocessing and feature selection inside training folds.
- [ ] Report macro-F1, balanced accuracy, per-class metrics, AUROC, and AUPRC as appropriate.
- [ ] Perform error analysis and sensitivity tests.
- [ ] Record random seeds, parameters, software versions, and outputs.

## Phase 6 — Biological interpretation and generalization

- [ ] Rank candidate discriminative k-mers or feature groups.
- [ ] Check whether candidates correlate with taxonomy or GC content.
- [ ] Map candidates to genomic context only with appropriate reference annotations.
- [ ] Compare against relevant external databases/literature.
- [ ] Test generalization on a separately held-out dataset or organism where scientifically justified.
- [ ] Clearly distinguish association from causal or functional claims.

## Phase 7 — RNA extension (future scope)

- [ ] Define the biological RNA task (transcript, viral RNA, non-coding RNA, etc.).
- [ ] Choose an appropriate RNA dataset and labels.
- [ ] Decide how to handle uracil (`U`), structure, transcript boundaries, and strand.
- [ ] Avoid assuming the bacterial genomic DNA pipeline transfers unchanged to RNA.

## Immediate next action

Start with Phase 1, not model training. The most important near-term task is to verify the 100-genome manifest-to-FASTA mapping and investigate the high ambiguous-base counts already visible in the saved QC report.


---

## Current status update — 16 November 2026

### Completed: Experiment 1 data preparation

- [x] Select 100 *E. coli* genomes (50 HP, 50 NHP).
- [x] Create genome-level 80/20 train/test split (80 train, 20 test).
- [x] Create contig-aware, non-overlapping 100 kb window inventory.
- [x] Extract reverse-complement-canonicalized normalized 3-mer, 4-mer, and 6-mer frequency features.
- [x] Create five genome-level CV folds, each validation fold balanced at 8 HP / 8 NHP.
- [x] Verify train/test genome separation and fold assignment integrity.

### Completed: First classical ML baselines

- [x] Train Logistic Regression, Linear SVM, and Random Forest on 3-mer, 4-mer, and 6-mer features.
- [x] Weight windows so each genome contributes equal total training weight.
- [x] Aggregate window scores to genome-level predictions before scoring.
- [x] Extract nucleotide-composition features (A/C/G/T frequencies and ambiguous-base fraction).
- [x] Compare k-mer representations against composition-only controls.
- [x] Bootstrap out-of-fold genome predictions to estimate uncertainty.

### Current best development result

6-mer Logistic Regression:
- Accuracy: 0.700
- F1: 0.721
- ROC-AUC: 0.788
- ROC-AUC 95% bootstrap interval: [0.684, 0.882]

This is a cross-validation result on the 80-genome development set, not a held-out test result.

### Important unresolved methodological risks

- [ ] Investigate whether related genomes occur across different random CV folds.
- [ ] Examine HP/NHP label concentration across phylogenetic clusters.
- [ ] Design label-blind cluster-/phylogeny-aware validation.
- [ ] Compare phylogeny-aware performance with current random genome-level CV.
- [ ] Investigate the eleven all-ambiguous training windows excluded from ML-ready matrices (all are NHP).
- [ ] Examine whether genome-level predictions are driven by a small number of windows or distributed across windows.

### Deferred

- [ ] Do not increase to 8-mers until the current 6-mer signal is investigated.
- [ ] Do not introduce neural networks or transformers yet.
- [ ] Do not use the held-out 20-genome test set for model selection.
- [ ] Do not claim biological mechanisms or causal pathogenicity motifs from predictive features alone.

### Immediate next phase: investigate the source of the 6-mer signal

1. Compute pairwise genome relatedness (ANI or a suitable approximation) without using labels.
2. Cluster genomes using a predeclared relatedness criterion.
3. Inspect class composition within clusters.
4. Construct cluster-held-out folds so related genomes do not cross training/validation boundaries.
5. Re-evaluate the baseline models and compare with the current random genome-level CV.

Only after this analysis should the project decide whether to test longer k-mers, alternative representations (such as TF-IDF or embeddings), or neural sequence models.

