# Part 1 — Building the dataset and the first model

**Owner:** _Person 1_ · **Experiment:** dataset pipeline + Experiment 1 · **Brief tasks:** 1 (DNA as a language), 4 (simple models), deliverable "curated dataset" + "sequence-to-language pipeline"

**Your story in one line:** We built a balanced 100-genome *E. coli* dataset, turned each genome into k-mer "words", and a plain logistic regression on 6-mer frequencies separated human-pathogenic from non-pathogenic genomes at AUC 0.79 — a result that looked great and that Part 2 then takes apart.

---

## What you own (your zip)

| Path | What it is |
|---|---|
| `README.md`, `.gitignore`, `requirements.txt`, `docs/SETUP.md` | Repo foundation — you commit first |
| `scripts/common/paths.py` | Shared paths |
| `scripts/01_data/` | `inspect_bacspad.py` (audit of the 6,039-genome BacSPaD table), `select_ecoli.py` (50 HP + 50 NHP, seed 42) |
| `scripts/02_download/` | Split into NCBI assemblies vs GenBank fallback; Entrez download of the 8 fallback genomes |
| `scripts/03_qc/` | Accession audit; FASTA integrity audit (length, GC, non-ACGT symbols) |
| `scripts/04_representation/prepare_midsem_dataset.py` | Mid-sem: raw sequence → 3-, 4-, 6-mer token strings |
| `scripts/experiment_1/01–08` | Split, windows, k-mer features, CV folds, baseline models, composition control, bootstrap |
| `data/metadata/ecoli/**`, `data/processed/experiment_1/**`, `data/processed/midsem/**` | Manifests, splits, folds, window inventories |
| `analysis/dataset_audit/`, `analysis/ecoli/`, `analysis/experiment_1/` | Audit figures/tables, QC tables, Experiment 1 results |
| `docs/METHODOLOGY.md`, `docs/PROJECT_HISTORY.md`, `docs/ROADMAP.md` | Methods and history from the start of the project |

## What was done

1. **Audit the source table (BacSPaD).** 6,039 genomes, 89 columns. Labels heavily skewed: HP 5,502 (91%), NHP 490 (8%), 47 missing. 535 species, 192 genera; 49 species contain both HP and NHP. Figures: `analysis/dataset_audit/figures/` (label distribution, GC by class, genome length by class).
2. **Pick one species.** Using one species (*E. coli*) removes the biggest shortcut — "different species have different DNA" — so the model can't just learn taxonomy.
3. **Balanced pilot.** 50 HP + 50 NHP, random seed 42 (`ecoli_100_manifest.csv`).
4. **Download + QC.** 92 genomes from NCBI assemblies, 8 from GenBank fallback (~505 MB). Integrity audit records contig count, length, GC and N/IUPAC counts per genome.
5. **DNA as a language (Task 1).** Alphabet A/C/G/T → overlapping k-mers as words, k = 3, 4, 6. Reverse-complement words are merged ("canonical"), so 32 / 136 / 2,080 features. Any k-mer touching an ambiguous base is skipped.
6. **Experiment 1 design.**
   - 80/20 genome-level split (40/40 train, 10/10 test); the 20 test genomes are never touched during development.
   - Each contig cut into non-overlapping **100 kb windows** → 4,037 usable train windows, 1,029 test.
   - Each window inherits its genome's label (weak supervision); each genome gets equal total weight.
   - Genome score = mean of its window scores. **AUC is computed per genome**, not per window.
   - 5 genome-level CV folds (8 HP + 8 NHP each); scaler inside the pipeline; default hyperparameters (no tuning).
   - Models: logistic regression, linear SVM, random forest. Control: composition only (A/C/G/T + ambiguous fraction).

## Results

Cross-validated ROC-AUC on the 80 development genomes (`analysis/experiment_1/representation_comparison.csv`):

| Representation | Logistic Reg. | Linear SVM | Random Forest |
|---|---:|---:|---:|
| 3-mer (32 features) | 0.559 | 0.561 | 0.681 |
| 4-mer (136) | 0.633 | 0.631 | 0.686 |
| **6-mer (2,080)** | **0.788** | 0.775 | 0.678 |
| Composition (5) | 0.556 | 0.567 | 0.564 |

- Bootstrap 95% CI for 6-mer LR: **0.785 [0.684, 0.882]**. Composition LR: 0.556 [0.426, 0.681].
- 6-mer LR beats composition by **+0.231 [0.108, 0.355]**, positive in 100% of bootstrap resamples.
- **Longer words carry more information**: 3-mer ≈ composition, 4-mer a bit better, 6-mer clearly best — this is the first answer to Task 1's "how does k affect what is captured".

## What to say (≈3 minutes)

1. "The brief says DNA is a four-letter language. We took that literally: letters are A, C, G, T; words are overlapping k-mers; a genome is a document."
2. "We started from BacSPaD, 6,039 labelled bacterial genomes. It's 91% pathogenic, and it mixes 535 species — so a model could 'detect disease' just by recognising species. We removed that by using only *E. coli*, balanced 50 pathogenic / 50 not."
3. "Genomes are 5 million letters, so we cut them into 100 kb windows, counted words in each window, trained on windows, and scored each genome by averaging its windows. We always evaluate per genome, never per window, so one genome can't be in train and test at once."
4. "Result: 6-letter words give AUC 0.79; plain letter composition only 0.56. The gap is significant — the bootstrap interval for the difference is 0.11 to 0.36. And the effect of k is clear: 3-mers ≈ composition, 6-mers much better."
5. "So on paper the AI can tell pathogenic from non-pathogenic DNA. But our own methodology notes flagged two worries already: related strains could sit on both sides of a fold, and 11 windows dropped for being all-N were *all* from non-pathogenic genomes. [Part 2] tests whether 0.79 is real."

## Questions you might get

- **Why windows and not whole genomes?** 80 genomes vs 2,080 features is too few rows for a stable model; windows give ~4,000 rows. But the genome stays the unit of evaluation, so windows don't inflate the sample size at test time.
- **Why canonical k-mers?** DNA is double-stranded; a word and its reverse complement are the same site read from the other strand, and assembly strand is arbitrary.
- **Why logistic regression first?** It's the simplest model whose weights we can read; the brief asks to compare simple models with advanced ones (Parts 3–4 do CNN and transformer).
- **Did you tune anything on the test set?** No. Default C, fixed RF settings, and the 20 test genomes were held out.
- **Why random forest is worse on 6-mers?** 2,080 weakly-informative, correlated features favour a linear model; RF does relatively better on the small 3-/4-mer sets.

## How to re-run

Genomes first (`docs/SETUP.md` §1). Do **not** re-run steps 01, 02, 04 — their outputs are the committed reference.

```bash
for k in 3 4 6; do for s in train test; do
  python scripts/experiment_1/03_extract_kmer_features.py --k $k \
      --manifest data/metadata/ecoli/experiment_1/${s}_manifest.csv \
      --output-dir data/processed/experiment_1/${s}
done; done
python scripts/experiment_1/05_train_baseline_models.py        # ~0.79 for 6-mer LR
python scripts/experiment_1/06_extract_composition_features.py
python scripts/experiment_1/07_train_composition_baseline.py
python scripts/experiment_1/08_evaluate_baseline_stability.py  # bootstrap CIs
```

## Handover → Part 2
"0.79 looks good. Is it pathogenicity, or something about where the genomes came from?"
