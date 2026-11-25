# Part 4 — Treating DNA like text: the NLP toolkit

**Owner:** _Person 4_ · **Experiment:** 4 (steps 01–08) · **Brief tasks:** 2 (word statistics, visualisation), 3 (Bag-of-Words, TF-IDF, word2vec, sequence vectors), 4 (model × representation grid, transformer), 5 (what the model learned, unseen sequences)

**Your story in one line:** Applying the standard NLP toolbox to DNA shows that word2vec learns real structure (synonymous codons sit together — but only within codon "boxes"), that every representation × model combination is at the level of pure noise for disease once lab + lineage are held out, and that a transformer only works if we give it words — the CNN's learned space is the only one where real and shuffled DNA separate.

---

## What you own (your zip)

| Path | What it is |
|---|---|
| `scripts/experiment_4/lang_common.py` | Shared helpers: encoding, k-mer counting, tokenisation, the transformer class; `--selftest` |
| `01_build_corpus.py` | Genome "text": k-mer counts per window and genome, codon text from predicted genes |
| `02_word_statistics.py` | Vocabulary vs k, rank-frequency, common/rare/surprising words, next-letter entropy, "disease words" vs a project-level null |
| `03_embeddings.py` | word2vec (skip-gram) on codon text and genome text; tests vs the genetic code |
| `04_transformer.py` | Transformer on real vs shuffled: nucleotide, 6-mer and conv-stem tokens |
| `05_representation_grid.py` | BoW / TF-IDF / word2vec × LR / tree / RF / MLP, four evaluation schemes, noise null |
| `06_visualize_space.py` | PCA / t-SNE / UMAP maps, neighbour-agreement scores |
| `07_interpret.py` | Words the disease model uses; CNN filters, motifs, period-3 filters; stability |
| `08_unseen_genomes.py` | Transfer to 6 other species without retraining |
| `run_all.sh` | Runs 01–09 in order |
| `analysis/experiment_4/**` (except `ai_claims*`) | Reports, figures, run logs; `*_fixed` folders are the final reruns |
| `docs/EXPERIMENT_4.md` | Brief task → script map, setup, run order |

## Results

### Task 2 — the statistics of the DNA language (`word_statistics/`)
- **Vocabulary explodes with k.** A 200 bp window contains 99% of possible 3-mers but only 8.7% of 6-mers and 0.6% of 8-mers → long words are sparse, which is why k-mer models need long windows.
- **Next-letter predictability is weak**: entropy falls only from 2.00 bits (random) to 1.93 bits with 7 letters of context.
- **Most avoided word: CTAG** (observed/expected 0.29, known to be avoided in *E. coli*). Over-represented: REP-palindrome and Chi-site fragments (e.g. CCAG, CGCC).
- **"Disease words"**: 41 significant 6-mers with real labels, but when labels are reassigned to whole projects at random, 13% of null runs produce at least as many (null 95th percentile: 71) → lab structure alone produces as many "disease words". **No word is exclusive to either class.**

### Task 3 — word2vec (`embeddings/`)
- Synonymous codons are closer than other pairs: AUC 0.723 (p ≈ 1e-12) on codon text; shuffling codons across genes destroys it (0.464), shuffling within a gene weakens it (0.621) → it comes from context, as word2vec should.
- **Words in similar contexts get similar vectors** — but mostly because they share spelling: cosine falls steadily with Hamming distance (0.38 → −0.09 for 6-mers). Reverse complements are *not* close (0.47–0.55).
- Part 3's V6 check: synonyms from different codon boxes (Leu TTA vs CTG) are no closer than random. So word2vec learned **codon boxes, not the genetic code**.

### Task 4 — representation × model (`representation_grid/`), disease task, genome AUC
| Scheme | Best cell | AUC | Pure noise, 95th pct |
|---|---|---|---|
| S1 random genome folds | 6-mer BoW + LR | 0.708 | 0.648 |
| S2 projects held out | 3-mer word2vec + MLP | 0.747 | 0.632 |
| **S3 lab + lineage held out** | TF-IDF 6-mer + tree | 0.649 | **0.633** |
| S4 20 test genomes | 3-mer word2vec + tree | 0.800 | 0.710 |

**30 random features score up to 0.74.** Under S3, only 1 of 39 cells beats the noise 95th percentile — fewer than the ~2 expected by chance. Fancier representations do not rescue the disease signal.

### Task 4 — transformer vs CNN (`transformer_fixed/`, real vs shuffled, 200 bp)
| Model | vs tetra | vs penta |
|---|---|---|
| transformer, nucleotide tokens | 0.504 | 0.512 |
| transformer, 6-mer tokens | 0.836 | 0.599 |
| transformer, conv stem | 0.833 | 0.623 |
| 6-mer LR | 0.826 | 0.608 |
| **CNN (Part 3)** | **0.934** | **0.913** |

The 6-mer transformer ≈ 6-mer LR: it learns word counts and nothing more. The nucleotide transformer stays at chance (it ignored position; Part 3's V1 check).

### Task 2/3 — the sequence space (`space_fixed/`)
- Genome maps cluster by **phylogroup (lift 2.0–4.2) and project (1.6–2.0)**, barely by label (1.1–1.2). Picture this in the PCA/UMAP plots.
- Real vs penta-shuffled windows: overlap completely in 6-mer and word2vec space (0.50); only the **CNN's learned space separates them (0.745)**; transformer spaces don't (0.51–0.52).

### Task 5 — what did the models learn? (`interpret/`, `unseen_genomes_fixed/`)
- Top disease-model words are ordinary (project R² 0.26–0.72 vs median 0.65 for all words) and **unstable across folds** (top-50 Jaccard 0.28–0.29).
- CNN: 22 of 64 filters have period-3 excess — the codon rhythm, learned from raw letters.
- **Unseen species, no retraining (real vs penta):** CNN 0.73 (Staphylococcus) → 0.97 (Pseudomonas); 6-mer LR 0.51–0.58. CNN transfer follows GC3 perfectly (ρ = 1.0 over 7 genomes): the CNN learned *E. coli*'s codon style, which carries over to bacteria with similar third-position GC.

## What to say (≈3–4 minutes)

1. "The brief asks us to apply NLP ideas to DNA, so we ran the full toolbox: word statistics, bag-of-words, TF-IDF, word2vec, a transformer, and maps of the sequence space."
2. "Word statistics: DNA's vocabulary is huge and sparse — a 200-letter window contains under 9% of possible 6-letter words. The rarest word, CTAG, is known to be avoided by *E. coli*. Knowing the previous 7 letters barely helps predict the next: 1.93 bits vs 2 for random."
3. "word2vec works like it does for English: codons that mean the same amino acid end up close together — but only if they're spelled alike. It learned codon boxes, not the genetic code."
4. "For disease, we tried 39 combinations of representation and model. The key control: 30 columns of random noise score up to 0.74 because each lab has one class. Under lab + lineage hold-out, our best cell is no better than noise."
5. "The transformer with 6-letter tokens matched word-count models exactly, and with single letters it learned nothing. The CNN is the only model whose internal space separates real from shuffled DNA."
6. "And on six species it never saw, the CNN still works — 0.73 to 0.97 — tracking how similar their codon style is to *E. coli*'s. So what the AI learned is the grammar of genes, not disease."

## Questions you might get

- **Why would random noise score 0.74?** With one class per project and few projects per fold, a random feature can line up with projects by chance. That's why every cell is compared to the 200-repetition noise distribution, not to 0.5.
- **Why does the 6-mer transformer only match LR?** Its tokens already *are* 6-mers; with ~48k training windows it reaches what counts give and doesn't discover codon phase. The CNN's convolutions have the right inductive bias.
- **What was the transformer bug?** PyTorch initialises token embeddings with std 1 but our positional embeddings much smaller, so position was ~50× weaker. Fixed with `--emb-std 0.02`; nucleotide model still at chance.
- **Why is S4 (0.800) not evidence?** 20 test genomes, still one class per lab; its noise 95th percentile is 0.71, and the best cell is a single decision tree — not robust.

## How to re-run

Needs Part 1's window inventories, Part 2's `lineage_table.csv`, and Part 3's ladder data + CNN models.

```bash
pip install gensim umap-learn pyrodigal tabulate
python scripts/experiment_4/lang_common.py --selftest
bash scripts/experiment_4/run_all.sh                  # steps 01-09 (08 only if data/genomes/other/*.fna exist)
# final reruns used in this guide:
python scripts/experiment_4/03_embeddings.py --reuse-genome-text
python scripts/experiment_4/05_representation_grid.py --tasks disease
python scripts/experiment_4/05_representation_grid.py --null-only
python scripts/experiment_4/04_transformer.py --tasks tetra penta --tokens nt kmer conv --emb-std 0.02 \
    --out-dir analysis/experiment_4/transformer_fixed
```

Other-species genome download: `docs/EXPERIMENT_4.md` → "Genomes for step 08".

## Handover → Part 5
"Every disease result so far is drowned by lab confounding. Can we find a dataset where both classes came from the *same* lab, and measure honestly how much sequence signal is left?"
