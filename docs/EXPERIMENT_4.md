# Experiment 4 — Completing the brief: language statistics, NLP representations, transformers, interpretation

Experiments 1–3 answered the core question (is there order in DNA beyond word counts, and what is it?)
but skipped parts of the course brief: word statistics, TF-IDF, word2vec and sequence embeddings,
dimensionality-reduction maps, a transformer, model interpretation, transfer to unseen sequences and
AI-generated explanations. Experiment 4 fills those gaps, reusing the same 100 genomes, the same
80/20 genome split and the evaluation schemes from Experiment 2.

## Brief task → script

| Brief task | What answers it | Script |
|---|---|---|
| 1. DNA as a language, effect of k | Exp 1 (k = 3, 4, 6), Exp 3 ladder (k = 1–8), sparsity vs k | Exp 1–3, `02` |
| 2. Word frequencies, common/rare words | rank-frequency, most frequent / rarest / over- / under-represented words, entropy | `02_word_statistics.py` |
| 2. Words found only in disease genomes | class-exclusive and differential words vs a project-level permutation null | `02_word_statistics.py` |
| 2. Visualisation, clustering | PCA, t-SNE, UMAP of genome and window spaces, scored by neighbour agreement | `06_visualize_space.py` |
| 3. Bag-of-Words, TF-IDF | `bow_k*`, `tfidf_k*` representations | `05_representation_grid.py` |
| 3. word2vec, similar contexts → similar vectors | codon embeddings vs genetic code; reverse complements; spelling | `03_embeddings.py` |
| 3. Whole sequence as one vector | mean and TF-IDF-weighted mean word2vec vectors | `05`, `06` |
| 4. Simple vs advanced models | LR, decision tree, random forest, MLP; CNN (Exp 3); transformer | `05`, `04_transformer.py` |
| 4. Performance vs representation | representation × model grid on both tasks | `05_representation_grid.py` |
| 5. Patterns per class | disease-model words, CNN filter motifs and period-3 filters | `07_interpret.py` |
| 5. Meaningful pattern or artefact? | Exp 2 audit; project-level null (`02`); lab+lineage-held-out scoring (`05`); stability (`07`) | `02`, `05`, `07` |
| 5. Unseen sequences | 20 held-out genomes (all steps); other species without retraining | `08_unseen_genomes.py` |
| 6. AI-generated explanations vs verified | fixed prompt, answers from 4 tools, computational checks of their testable claims, claim log with verdicts | `09_ai_prompt.py`, `10_verify_ai_claims.py`, `docs/ai_explanations/` |
| 7. Final model and answer | report and presentation, built from all of the above | write-up |

## Setup (once, in the `dna` environment inside WSL)

```bash
pip install gensim umap-learn pyrodigal tabulate
# already installed for Experiment 3: numpy pandas scipy scikit-learn matplotlib torch (CUDA)
python scripts/experiment_4/lang_common.py --selftest
echo "data/processed/experiment_4/" >> .gitignore    # corpus, k-mer counts, word2vec files (large)
```

Experiment 4 needs these Experiment 1–3 outputs to exist (they do if you ran Experiment 3):
`data/processed/experiment_1/{train,test}/window_inventory_by_genome.csv`,
`analysis/experiment_2/lineage/lineage_table.csv`,
`data/processed/experiment_3/ladder/windows_L200.tsv.gz`,
`analysis/experiment_3/cnn/models/*.pt` and `analysis/experiment_3/cnn/results.csv`.

## Run order (from the repository root)

```bash
python scripts/experiment_4/01_build_corpus.py --workers 4          # ~15-30 min
python scripts/experiment_4/02_word_statistics.py                   # ~5-10 min
python scripts/experiment_4/03_embeddings.py --workers 8            # ~10-30 min
python scripts/experiment_4/04_transformer.py                       # GPU, ~15-25 min for 6 models
python scripts/experiment_4/05_representation_grid.py               # CPU, ~30-60 min
python scripts/experiment_4/06_visualize_space.py                   # ~5 min
python scripts/experiment_4/07_interpret.py                         # ~5-15 min
python scripts/experiment_4/08_unseen_genomes.py --fasta data/genomes/other/*.fna   # after downloading, below
python scripts/experiment_4/09_ai_prompt.py                         # seconds
```

Or all at once: `bash scripts/experiment_4/run_all.sh` (stops at the first error).

### After the first run (fixes and Task 6)

```bash
python scripts/experiment_4/03_embeddings.py --reuse-genome-text          # centred cosines + 2nd control
python scripts/experiment_4/05_representation_grid.py --tasks disease     # balanced folds + noise row
python scripts/experiment_4/05_representation_grid.py --null-only         # 200-rep noise null
python scripts/experiment_4/09_ai_prompt.py                               # prompt for the AI tools
# ... collect answers from the AI tools into docs/ai_explanations/answers/ ...
python scripts/experiment_4/10_verify_ai_claims.py --fasta data/genomes/other/*.fna \
    --names Pseudomonas Salmonella Bacillus Staphylococcus Mycobacterium Klebsiella
# transformer follow-up suggested by the AI explanations (step 10, V1):
python scripts/experiment_4/04_transformer.py --tasks tetra penta --tokens nt kmer conv --emb-std 0.02 \
    --out-dir analysis/experiment_4/transformer_fixed
```

Each step writes a `report.md` in its `analysis/experiment_4/<step>/` folder. Send me the `report.md`
files (and the PNGs if you can) after the run, and I will check them and fold them into the write-up.

## Genomes for step 08 (other species)

NCBI is reachable from your machine. With the NCBI `datasets` CLI (already used for the E. coli downloads):

```bash
mkdir -p data/genomes/other && cd data/genomes/other
for acc in GCF_000006945.2 GCF_000240185.1 GCF_000009045.1 GCF_000013425.1 GCF_000006765.1 GCF_000195955.2; do
  datasets download genome accession $acc --include genome --filename $acc.zip && unzip -o -q $acc.zip -d $acc
done
find . -name "*_genomic.fna" -exec cp {} . \;
cd ../../..
```

Intended: Salmonella enterica LT2, Klebsiella pneumoniae HS11286 (close relatives); Bacillus subtilis 168,
Staphylococcus aureus NCTC 8325 (Gram-positive, low GC); Pseudomonas aeruginosa PAO1, Mycobacterium
tuberculosis H37Rv (high GC). Check the organism name in each downloaded file header before running,
then pass matching `--names`, e.g.
`--names Salmonella Klebsiella Bacillus Staphylococcus Pseudomonas Mycobacterium` in the same order as the files.

## Design notes

- Everything learned from data (TF-IDF weights, word2vec, models) is fitted on the 80 training genomes only.
- The disease task is always reported four ways (random folds, projects held out, lab + lineage held out,
  20 test genomes). Only the lab + lineage scheme is evidence about pathogenicity (Experiment 2).
- Built-in controls: k-mer and averaged-word2vec features of order ≤ the shuffle order must score exactly 0.5
  (averaging word vectors is a linear function of k-mer counts); shuffled-context word2vec for the codon test;
  project-level permutation null for disease words; letter-shuffled elements as the null for filter motifs;
  an i.i.d. random genome in step 08 should score ~0.5.
- All scripts were run end to end on a small synthetic genome set before release (they cannot test the
  biology, only that the code runs and the controls behave).
