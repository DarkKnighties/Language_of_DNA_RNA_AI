# Can AI Understand the Language of DNA?

> If DNA is a four-letter language, can an AI learn enough of its grammar, vocabulary and context
> to recognise sequence patterns associated with disease?

We treat bacterial genomes as text: **A, C, G, T are the alphabet, k-mers are the words, a genome is a
document**. We then apply the NLP and machine learning toolbox (bag-of-words, TF-IDF, word2vec,
logistic regression, CNNs, transformers) to see what an AI can learn from it, and how much of that is
really about disease.

```
DNA  →  Alphabet  →  Words (k-mers)  →  Embeddings  →  AI Model  →  Patterns  →  Explanation
```

---

## Key findings

**The AI learns real grammar in DNA.**
- Real DNA can be told apart from shuffled DNA that keeps *every* 5-letter word count identical.
  A small CNN does this at **AUC 0.91**; word-count models manage only **0.61**.
- Most of what the CNN sees is the **three-letter codon rhythm of genes**. A linear model that counts
  short words by reading-frame position recovers ~90% of the CNN's advantage.
- Between genes, the over-represented words are **REP palindromes and tRNA motifs** (22 of the top 30).
- This knowledge transfers: on six bacterial species it never saw, the CNN scores **0.73–0.97**.

**But it does not learn the grammar of disease.**
- On human-pathogenic vs non-pathogenic *E. coli*, 6-mers first scored **AUC 0.79**.
- No sequencing project in the data contained both classes, so the model was recognising the **lab**.
  With lab and lineage held out together, accuracy fell to **chance (~0.45)**.
- In a same-lab cohort (avian *E. coli*), six assembly-quality numbers with no DNA at all score
  **0.66**. DNA sequence alone scores 0.60, and adds only **+0.03 AUC** on top of the metadata:
  real and reproducible, but far too small to call "reading".

| Question | Model | Result |
|---|---|---|
| Pathogenic vs not, random folds (Exp 1) | 6-mer logistic regression | 0.79 |
| Same, lab + lineage held out (Exp 2) | 6-mer logistic regression | 0.38–0.49 (chance) |
| Real vs 5-let shuffled DNA, 200 bp (Exp 3) | 6-mer LR / **CNN** | 0.61 / **0.91** |
| Same, transformer (Exp 4) | 6-mer tokens / nucleotide tokens | 0.60 / 0.51 |
| Same-lab cohort, lineage grouped (Exp 5) | metadata / 6-mer / both | 0.66 / 0.60 / 0.69 |

Full answer: [`docs/FINAL_ANSWER_TASK7.md`](docs/FINAL_ANSWER_TASK7.md)

---

## Experiments

| # | Experiment | Question | Write-up |
|---|---|---|---|
| 1 | **Window-based baseline** | Can k-mer frequencies separate human-pathogenic from non-pathogenic *E. coli*? | [`METHODOLOGY.md`](docs/METHODOLOGY.md) §11 |
| 2 | **Confounding audit** | Is the 0.79 pathogenicity, or lab and lineage? | [`EXPERIMENT_2.md`](docs/EXPERIMENT_2.md) |
| 3 | **Real vs shuffled DNA** | Does DNA have order beyond word counts, and what is it? | [`experiment_3_plan.md`](docs/experiment_3_plan.md), [`final_results_and_writeup.md`](docs/final_results_and_writeup.md) |
| 4 | **NLP language toolkit** | What do word statistics, TF-IDF, word2vec and transformers learn? Does it transfer? | [`EXPERIMENT_4.md`](docs/EXPERIMENT_4.md) |
| — | **AI-generated explanations** | Do ChatGPT, Gemini, Claude and DeepSeek explain our results correctly? | [`task6_ai_explanations.md`](docs/task6_ai_explanations.md) |
| 5 | **Same-lab cohort** | With the lab removed by design, is any sequence signal left? | [`EXPERIMENT_5.md`](docs/EXPERIMENT_5.md) |

### Coverage of the project brief

| Brief task | Where |
|---|---|
| 1. Represent DNA as a language; effect of *k* | Exp 1 (k = 3, 4, 6), Exp 3 (k = 1–8 ladder), Exp 4 (vocabulary vs k) |
| 2. Word frequencies, common/rare words, visualisation | Exp 4 steps 02, 06 |
| 3. Bag-of-Words, TF-IDF, word2vec, sequence vectors | Exp 4 steps 03, 05 |
| 4. Simple vs advanced models | Exp 1 (LR, SVM, RF), Exp 3 (CNN), Exp 4 (tree, MLP, transformer) |
| 5. What has the AI learned? Unseen sequences | Exp 2, Exp 3 controls + motifs, Exp 4 steps 07–08, Exp 5 |
| 6. AI-generated vs verified explanations | Exp 4 steps 09–10, `docs/ai_explanations/` |
| 7. Can the model "read" DNA? | [`docs/FINAL_ANSWER_TASK7.md`](docs/FINAL_ANSWER_TASK7.md) |

---

## Data

| Dataset | Used in | Genomes | Label |
|---|---|---|---|
| BacSPaD *E. coli* pilot | Exp 1–4 | 100 (50 / 50), 80 train / 20 test | HP = human-pathogenic, NHP = non-human-pathogenic |
| Mageiros et al. 2021, *Nat Commun* 12:765 | Exp 5 | 271 (147 / 124), one lab, UK broilers | Infection (systemic disease) vs Asymptomatic (gut carriage) |
| NCBI reference genomes | Exp 4 transfer | 6 species | — |

Genomes are not stored in the repo (~3.3 GB). Manifests, splits and window inventories are, so every
committed result can be traced to exact accessions. See [`docs/SETUP.md`](docs/SETUP.md) to download them.

---

## Repository structure

```text
├── scripts/
│   ├── common/                 shared paths
│   ├── 01_data/                BacSPaD audit, E. coli pilot selection
│   ├── 02_download/            NCBI assembly / GenBank fallback retrieval
│   ├── 03_qc/                  accession and sequence integrity audits
│   ├── 04_representation/      k-mer tokenisation (mid-sem)
│   ├── experiment_1/           windows, k-mer features, CV folds, baseline models, bootstrap
│   ├── experiment_2/           provenance, project detection, lineage, grouped CV
│   ├── experiment_3/           shuffle ladder, k-mer LR, CNN, feature controls, genes, motifs
│   ├── experiment_4/           corpus, word stats, word2vec, transformer, grid, maps,
│   │                           interpretation, unseen species, AI prompt + claim checks
│   └── experiment_5/           avian cohort, metadata floor, paired tests, Mash, stability
├── data/
│   ├── metadata/{ecoli,avian}/ manifests, train/test splits, CV folds
│   └── processed/              window inventories (large feature matrices are git-ignored)
├── analysis/                   results per experiment: tables, figures, report.md per step
└── docs/                       methodology, experiment write-ups, AI explanations, team guides
```

---

## Getting started

```bash
git clone https://github.com/<owner>/Language_of_DNA_RNA.git
cd Language_of_DNA_RNA
python -m venv .venv && source .venv/bin/activate
python -m pip install -r requirements.txt
pip install torch --index-url https://download.pytorch.org/whl/cu128   # GPU; or `pip install torch` for CPU
```

Windows users: run inside WSL (Ubuntu). Smart App Control blocks the pandas/Biopython DLLs on native Windows.

Every result is already committed under `analysis/`, so no re-run is needed to read them. To reproduce:

```bash
# quick checks that need no genomes
python scripts/experiment_3/01_build_shuffle_dataset.py --selftest
python scripts/experiment_3/04_feature_controls.py --selftest
python scripts/experiment_4/lang_common.py --selftest

# full pipeline: download genomes first (docs/SETUP.md), then follow each experiment's run order
```

Run commands per experiment: [`docs/SETUP.md`](docs/SETUP.md) and the guides in [`docs/team/`](docs/team/).

---

## Methodological safeguards

- **The genome is the unit.** Windows from one genome never appear on both sides of a split; AUC is computed per genome.
- **No test-set tuning.** Everything learned (scalers, TF-IDF, word2vec, models) is fitted on training genomes only; default hyperparameters unless a sweep is reported.
- **Grouped cross-validation.** Folds hold out projects, lineages, sequence types or clonal clusters, with a random-purge control to separate "less data" from "removed the confounder".
- **Controls that must fail.** k-mer models at k ≤ shuffle order must score exactly 0.500; label permutations, pure-noise features and project-level nulls calibrate every disease result.
- **Mistakes kept on record.** One null test in Exp 5 was too weak and certified a negative effect as real; it is documented in [`EXPERIMENT_5.md`](docs/EXPERIMENT_5.md).

## Limitations

- Bacterial DNA only, mostly *E. coli*; no RNA-specific data.
- Two different definitions of "pathogenic" (BacSPaD human labels; avian clinical infection).
- Windows inherit genome labels (weak supervision), so signals confined to a few genes may be diluted.
- Farm/flock is not recorded in the avian metadata; Mash clonal clusters are the closest proxy.
- "Language" is an analogy for representation; it does not imply DNA has semantics like a human language.

---

## Team

| Part | Member | Contribution | Guide |
|---|---|---|---|
| 1 | _Name_ | Dataset curation, k-mer pipeline, Experiment 1 baseline | [`PART_1`](docs/team/PART_1_data_and_baseline.md) |
| 2 | _Name_ | Experiment 2: confounding audit | [`PART_2`](docs/team/PART_2_confounding_audit.md) |
| 3 | _Name_ | Experiment 3: real vs shuffled DNA, CNN; AI-generated explanations | [`PART_3`](docs/team/PART_3_real_vs_shuffled_and_ai_explanations.md) |
| 4 | _Name_ | Experiment 4: NLP language toolkit | [`PART_4`](docs/team/PART_4_nlp_language_toolkit.md) |
| 5 | _Name_ | Experiment 5: same-lab cohort; final answer | [`PART_5`](docs/team/PART_5_same_lab_and_final_answer.md) |

Course project, BITS Pilani K. K. Birla Goa Campus.
