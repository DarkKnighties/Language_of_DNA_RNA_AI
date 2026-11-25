# Project History and Work Completed

## 1. Purpose of this document

This document reconstructs the work represented by the supplied project snapshot, scripts, audit outputs, and directory tree. It distinguishes:

- **Recorded result:** present in a saved report or output file.
- **Implemented:** logic exists in a source script.
- **Snapshot evidence:** the supplied local directory tree shows files, but the underlying large data files were not supplied for independent inspection here.
- **Not yet verified:** a script or stage exists, but its successful execution from a clean environment has not been demonstrated.

This distinction is important. A source file is evidence of implementation, not proof that its outputs are correct or reproducible.

## 2. Initial problem framing

The project began from the idea of applying sequence-representation and machine-learning techniques to DNA/RNA. The analogy is that a biological sequence can be segmented into short subsequences and represented similarly to tokens in a text corpus.

The initial practical task was narrower: explore a genome-level pathogenicity-labelled dataset and build a manageable pilot before attempting ML.

The labels used in the supplied BacSPaD metadata are:

- `HP`: human-pathogenic
- `NHP`: non-human-pathogenic

The current codebase operates on bacterial genomic DNA. RNA-specific processing has not yet been implemented.

## 3. BacSPaD metadata audit

### 3.1 Why audit first?

Training immediately on the full dataset would conceal important properties of the data. Before model selection, the project needed to establish:

- class balance;
- missingness;
- taxonomic composition;
- variation in GC content and genome length;
- whether the two labels coexist within the same species or genus.

The script `scripts/01_data/inspect_bacspad.py` loads:

```text
data/raw/bacspad/Genomes_labeled.csv
```

It creates numeric working versions of selected metadata columns while leaving the original input unchanged. The columns include `gc_content`, `genome_length`, `checkm_compl_final`, and `checkm_contam_final`. Commas and percent signs are stripped before numeric conversion; unconvertible values become missing in the derived numeric columns.

### 3.2 Dataset size and labels

The saved audit report records 6,039 genomes and 89 columns.

| Label | Count | Percentage |
|---|---:|---:|
| HP | 5,502 | 91.11% |
| NHP | 490 | 8.11% |
| Missing (`nan`) | 47 | 0.78% |

The imbalance is substantial. A trivial classifier predicting HP for every labelled row would already achieve high raw accuracy, so accuracy alone would be a poor evaluation metric.

The 47 missing labels also need an explicit policy before supervised learning. They should not silently be treated as a third biological class.

### 3.3 Taxonomic diversity and confounding

The audit records:

- 535 unique species;
- 192 unique genera;
- 95 unique families;
- 49 species containing both HP and NHP genomes;
- 41 genera containing both HP and NHP genomes.

The script builds species-by-label and genus-by-label contingency tables and exports lists of taxa containing both classes.

Why this matters: a classifier may exploit taxonomic identity or lineage-specific sequence composition rather than learn sequence patterns associated with pathogenicity. Taxa containing both labels are potentially useful for more controlled comparisons. They do not, by themselves, solve strain-level confounding.

### 3.4 Metadata summaries

The audit computes class-wise descriptive statistics for GC content and genome length.

Recorded GC content:

| Class | Mean | Median | Standard deviation |
|---|---:|---:|---:|
| HP | 50.973 | 51.949 | 11.858 |
| NHP | 46.823 | 46.549 | 9.630 |

Recorded genome length:

| Class | Mean (bp) | Median (bp) | Standard deviation (bp) |
|---|---:|---:|---:|
| HP | 4,137,192.6 | 4,273,600.0 | 1,518,867.3 |
| NHP | 3,762,891.8 | 3,284,789.0 | 1,451,536.3 |

These are descriptive differences in this dataset. They do not establish that GC content or genome length causes pathogenicity, nor that these features will generalize to a controlled population.

The report also records 5,977 numeric values for each of the four converted metadata fields. For `gc_content`, 6 non-missing values could not be converted; for `genome_length`, 4 could not be converted; the two CheckM fields had no non-convertible non-missing values.

### 3.5 Audit artifacts

The script writes:

- `analysis/dataset_audit/tables/dataset_shape.csv`
- `columns.csv`
- `label_distribution.csv`
- `taxonomic_summary.csv`
- `missing_values.csv`
- `species_class_distribution.csv`
- `mixed_class_species.csv`
- `genus_class_distribution.csv`
- `mixed_class_genera.csv`
- `gc_statistics.csv`
- `genome_length_statistics.csv`

It also creates three plots:

- `label_distribution.png`
- `gc_by_class.png`
- `genome_length_by_class.png`

The human-readable summary is `analysis/dataset_audit/reports/01_initial_dataset_audit.md`.

The report explicitly describes itself as an audit, not an ML result.

## 4. Choosing an *E. coli* pilot

### 4.1 Rationale

Rather than immediately training on a heterogeneous collection of hundreds of species, the project narrowed the first pilot to *Escherichia coli*.

This reduces one large source of variation: differences between distantly related species. It does not remove variation among *E. coli* strains, lineages, isolation sources, or genome assemblies.

### 4.2 Selection procedure

`scripts/01_data/select_ecoli.py`:

1. Loads the BacSPaD metadata CSV.
2. Filters the `species` column for the case-normalized value `Escherichia coli`.
3. Normalizes `pathogenicity_label` to uppercase.
4. Retains only `HP` and `NHP`.
5. Checks that at least 50 rows exist in each class.
6. Samples 50 HP and 50 NHP rows with `random_state=42`.
7. Concatenates and shuffles the selected rows with the same seed.
8. Adds IDs `ECOLI_001` through `ECOLI_100`.

The selected collection is therefore balanced by construction: 50 HP and 50 NHP.

### 4.3 Selection outputs

The script writes:

- `data/metadata/ecoli/ecoli_100_manifest.csv`
- `data/metadata/ecoli/ecoli_hp_50.csv`
- `data/metadata/ecoli/ecoli_nhp_50.csv`

The supplied project tree also shows corresponding class-specific CSVs and a manifest copy under `data/processed/midsem/`. Their duplication should be reviewed and a single canonical location established.

The balanced design is useful for a pilot but is not representative of real-world class prevalence. It also does not guarantee matching on lineage, source, assembly quality, or other covariates.

## 5. Accession inspection and genome acquisition preparation

### 5.1 Accession audit

`scripts/03_qc/inspect_ecoli_accessions.py` checks whether selected manifest rows contain values for fields including:

- `genome_id`
- `genome_name`
- `pathogenicity_label`
- `assembly_accession`
- `refseq_accessions`
- `genbank_accessions`

It prints non-null/non-empty counts and example values, then writes a compact accession audit under `analysis/ecoli/sequence_qc/`.

### 5.2 Split into assembly and fallback groups

`scripts/02_download/prepare_ecoli_download.py` loads the 100-genome manifest and separates rows based on whether `assembly_accession` is present.

It writes:

- `data/metadata/ecoli/assembly_accessions.txt`
- `data/metadata/ecoli/genbank_fallback.csv`

The supplied tree shows 92 assembly accessions and 8 fallback records.

This script prepares accession lists and metadata. It does not perform the assembly downloads itself.

### 5.3 Fallback retrieval

`scripts/02_download/download_ecoli_fallback.py` uses Biopython's `Bio.Entrez` and `Bio.SeqIO`:

- calls Entrez `efetch` against the `nuccore` database;
- requests FASTA text;
- parses returned records;
- preserves the requested accession in FASTA headers;
- writes one `.fna` file per fallback genome ID;
- waits 0.4 seconds between accession requests.

The original supplied archive contains a hardcoded Entrez email. The working repository was instructed to replace this with an environment variable before committing. Verify the committed version rather than relying on the older archive snapshot.

The assembly download procedure is not represented by a dedicated downloader in the supplied scripts. The tree shows downloaded assembly data, including NCBI Datasets metadata and FASTA files, but the exact command/tool version used to obtain them should be documented.

## 6. Genome collection represented in the local snapshot

The supplied local tree shows:

```text
data/genomes/ecoli/
├── assemblies/
│   ├── md5sum.txt
│   ├── ncbi_dataset/
│   │   └── data/
│   │       ├── assembly_data_report.jsonl
│   │       ├── dataset_catalog.json
│   │       └── <assembly accession directories and .fna files>
└── fallback/
    └── ECOLI_XXX.fna
```

The snapshot showed 92 assembly FASTA files and 8 fallback FASTA files, for 100 FASTA files in total. The directory occupied approximately 505 MB.

These large sequence files were excluded from the initial Git commit. The uploaded project archive used for this documentation did not include the genome FASTAs, so their contents could not be independently re-read during documentation preparation.

## 7. Sequence integrity audit

### 7.1 Purpose

Before deriving sequence features, the project implemented a FASTA audit to identify empty files, sequence lengths, GC content, and non-ACGT symbols.

`scripts/03_qc/audit_ecoli_sequences.py`:

- reads each FASTA file;
- counts FASTA records;
- sums sequence lengths across records;
- calculates GC percentage over canonical A/C/G/T bases;
- counts every character outside A/C/G/T;
- records the frequency of each non-ACGT symbol.

It expects 100 manifest rows, 92 assembly FASTAs, and 8 fallback FASTAs. These are hardcoded pilot assumptions and should later be replaced with manifest-driven validation.

### 7.2 Meaning of ambiguous bases

The script calls all non-ACGT symbols “invalid” for its count. This is a computational definition, not a biological claim that all such symbols are errors.

For example, `N` commonly denotes an unknown nucleotide. IUPAC ambiguity codes such as `R`, `Y`, `W`, and `K` encode sets of possible bases. They should be handled explicitly rather than indiscriminately discarded.

### 7.3 Recorded audit output

The supplied audit CSV contains 100 rows:

- 92 assembly rows;
- 8 fallback rows;
- no zero-length genome rows;
- total sequence length approximately 521.8 million bases;
- minimum recorded genome length: 4,622,527 bp;
- maximum recorded genome length: 6,051,927 bp.

The CSV reports 8,144,207 non-ACGT symbols in total. Most of this count is `N` in a subset of assemblies. This is an important QC observation: the project should inspect per-genome ambiguity burden and decide whether high-ambiguity assemblies should be excluded, masked, or retained with explicit handling.

The GC percentage is calculated using only A/C/G/T in the denominator. Ambiguous symbols therefore do not contribute to the GC denominator.

### 7.4 Path provenance issue

The supplied audit CSV originally recorded paths under `data/genomes/ecoli_midsem/`, whereas the reorganized directory uses `data/genomes/ecoli/`. The path prefix was corrected before the initial Git commit. Future audit generation should always derive paths from the current canonical project root and current directory layout.

## 8. Initial k-mer representation

`scripts/04_representation/prepare_midsem_dataset.py` is the first bridge from raw genomic sequences to sequence tokens.

### 8.1 FASTA parsing

The script reads each FASTA record separately. It stores each record sequence in uppercase.

### 8.2 k-mer extraction

For each record, the script splits the sequence at any character outside A/C/G/T. It then generates overlapping k-mers within each resulting canonical segment.

For a sequence:

```text
ATGCGT
```

the 3-mers are:

```text
ATG TGC GCG CGT
```

The 4-mers are:

```text
ATGC TGCG GCGT
```

The 6-mer is:

```text
ATGCGT
```

The script generates token strings for `k = 3`, `4`, and `6`.

Splitting at non-ACGT symbols ensures that a k-mer does not cross an ambiguous position. It also means that ambiguous regions do not contribute k-mer tokens.

### 8.3 Output schema

The intended output is:

```text
data/processed/midsem/midsem_dataset.csv
```

with columns:

- `id`
- `sequence`
- `label`
- `kmers_3`
- `kmers_4`
- `kmers_6`

This is a tokenized sequence dataset, not yet a numerical feature matrix. The script writes space-separated k-mer strings; it does not calculate a fixed-length count vector, normalized frequency vector, TF-IDF representation, or embedding.

### 8.4 Important implementation detail to revisit

K-mers are generated separately for each FASTA record, so windows do not cross contig/record boundaries. However, the `sequence` output field is built by concatenating all records without a delimiter. That combined string can imply artificial adjacency between contigs. Preserve record boundaries in the stored representation or use a clearly defined separator/structured format before downstream analysis.

The supplied tree does not show `midsem_dataset.csv`, so successful execution and output validation are not established.

## 9. Repository organization and Git baseline

The project was reorganized into numbered pipeline stages:

- `01_data`
- `02_download`
- `03_qc`
- `04_representation`
- `05_ml`

Analysis outputs are kept separately under `analysis/`, while source scripts are under `scripts/`.

The initial Git repository was created locally and pushed to GitHub:

- Repository: `DarkKnighties/Language_of_DNA_RNA`
- Branch: `main`
- Initial commit: `b9d10fa`
- Commit message: `Initial commit: genomic data analysis pipeline`

The initial commit tracks code, reports, plots, tables, and selected metadata. Large genome files, raw source data, archives, and generated full sequence data are excluded by `.gitignore`.

The reported Git status after pushing was clean and synchronized with `origin/main`.

## 10. Current stopping point

At the end of the documented work:

**Completed or present**
- BacSPaD audit outputs;
- 100-genome balanced *E. coli* manifest;
- 92/8 assembly/fallback accession split;
- fallback retrieval script;
- sequence QC script and saved audit CSV;
- initial 3-, 4-, and 6-mer generation script;
- reorganized source tree;
- initial GitHub commit.

**Not established**
- a clean-clone end-to-end run;
- fully automated assembly download;
- successful creation of the k-mer CSV in the current tree;
- numerical feature engineering;
- exploratory ML analysis;
- supervised or unsupervised model results;
- biologically validated conclusions.

The next phase should verify and stabilize the data pipeline before any model results are reported.


---

## 11. Experiment 1: window-based dataset and baseline modelling (16 November 2026)

This section records the work completed after the earlier stopping point in this document. It supersedes the earlier statement that numerical feature engineering and supervised model results had not yet been established.

### 11.1 Dataset split and window inventory

The 100-genome *E. coli* pilot was divided by genome into:
- 80 development genomes (40 HP, 40 NHP);
- 20 held-out test genomes (10 HP, 10 NHP).

The split manifests and five-fold assignments are stored under `data/metadata/ecoli/experiment_1/`. No genome appears in both partitions. Cross-validation is performed only within the 80-genome development partition.

Non-overlapping 100,000 bp windows are extracted independently within each contig. No window crosses a contig boundary. Incomplete terminal fragments are inventoried but not included in the first feature matrices.

Window inventory:
- Train: 4,048 complete windows; 4,037 ML-ready k-mer windows.
- Test: 1,029 complete and ML-ready windows.

Eleven training windows had no valid k-mers and were excluded from ML-ready k-mer matrices. All eleven belong to NHP genomes. This must be treated as a possible selection artefact during interpretation.

### 11.2 K-mer feature extraction

`scripts/experiment_1/03_extract_kmer_features.py` generates reverse-complement-canonicalized normalized k-mer frequency features for k = 3, 4, and 6.

| Representation | Feature count | Training ML-ready windows |
|---|---:|---:|
| 3-mer | 32 | 4,037 |
| 4-mer | 136 | 4,037 |
| 6-mer | 2,080 | 4,037 |

The held-out test matrices were also generated, but they have not been used for model evaluation or selection.

### 11.3 Genome-level cross-validation

`scripts/experiment_1/04_create_cv_folds.py` creates five folds, each with 8 HP and 8 NHP validation genomes. All windows from a genome remain in one fold.

Model training uses equal total sample weight per genome. Window-level prediction scores are averaged within each genome, and metrics are calculated over the 80 genome-level out-of-fold predictions.

### 11.4 Classical ML baselines

The following scripts implement the baseline experiments:

- `scripts/experiment_1/05_train_baseline_models.py`
- `scripts/experiment_1/06_extract_composition_features.py`
- `scripts/experiment_1/07_train_composition_baseline.py`
- `scripts/experiment_1/08_evaluate_baseline_stability.py`

Three models were compared: Logistic Regression, Linear SVM, and Random Forest. The k-mer experiment tested 3-mer, 4-mer, and 6-mer representations. A separate composition control used A/C/G/T frequencies and ambiguous-base fraction.

The best observed development CV result was 6-mer Logistic Regression:
- Accuracy: 0.7000
- Precision: 0.6739
- Recall: 0.7750
- F1: 0.7209
- ROC-AUC: 0.7875

The best composition ROC-AUC was 0.5669 (Linear SVM). Composition Logistic Regression had recall 0.950 but precision 0.5429 and ROC-AUC 0.5563; its high recall therefore does not indicate strong class discrimination.

The 6-mer Logistic Regression ROC-AUC bootstrap estimate was 0.785, with a 95% percentile interval [0.684, 0.882]. Its paired ROC-AUC difference versus composition Logistic Regression was 0.231, with interval [0.108, 0.355]. The paired difference versus composition Linear SVM was 0.219, with interval [0.096, 0.352].

Results are saved under `analysis/experiment_1/`:
- `baseline_cv_results.csv`
- `baseline_cv_genome_predictions.csv`
- `composition_cv_results.csv`
- `composition_cv_genome_predictions.csv`
- `representation_comparison.csv`
- `baseline_bootstrap_confidence_intervals.csv`
- `baseline_paired_bootstrap_comparison.csv`

### 11.5 Current interpretation and limitations

The current results indicate that 6-mer frequency features outperform the simple nucleotide-composition control under the present random genome-level cross-validation design. They do not establish biological causality or prove that the model has learned pathogenicity-specific grammar.

Important unresolved concerns:
1. Related genomes may occur in different random folds, allowing lineage-specific signatures to act as proxies for class.
2. Every window inherits its parent genome's label, although not every window necessarily contains class-relevant sequence information.
3. The eleven excluded all-ambiguous windows are all from NHP genomes.
4. Bootstrap intervals quantify resampling uncertainty in the existing out-of-fold predictions; they do not resolve phylogenetic confounding or all training-sample variability.

No held-out test evaluation has been performed. The next priority is to investigate genome relatedness and class distribution across lineages, then construct a label-blind phylogeny-/cluster-aware validation split. Increasing k to 8 or moving to neural models is deferred until this issue is examined.

