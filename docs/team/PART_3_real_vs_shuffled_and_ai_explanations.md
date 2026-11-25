# Part 3 — Is there grammar beyond word counts? (+ asking AIs to explain it)

**Owner:** _Person 3_ · **Experiment:** 3, plus Task 6 · **Brief tasks:** 1 (effect of k), 4 (CNN vs simple models), 5 (what patterns), 6 (AI-generated vs verified explanations)

**Your story in one line:** Real DNA can be told apart from shuffled copies that keep every word count up to 5 letters; a small CNN does this far better than word counts (0.91 vs 0.61), and the extra it sees is mostly **codon rhythm inside genes** and **specific motifs (REP palindromes, tRNA arms) between genes**. We then gave our findings to four AI tools and checked their 103 claims against the data.

---

## What you own (your zip)

| Path | What it is |
|---|---|
| `scripts/experiment_3/01_build_shuffle_dataset.py` | Windows of real DNA + k-let shuffles (Euler-path shuffle, keeps every k-mer count exactly) |
| `scripts/experiment_3/02_kmer_baselines.py` | k-mer LR for k = 1…6, PCA plots, AUC-vs-k |
| `scripts/experiment_3/03_cnn.py` | Dilated 1D CNN on one-hot DNA (GPU) |
| `scripts/experiment_3/04_feature_controls.py` | What explains the CNN's edge? Longer/strand words vs reading-frame features |
| `scripts/experiment_3/05_annotate_genes.py`, `06_intergenic_motifs.py` | Gene calls (pyrodigal); coding vs intergenic; enriched 8-mers |
| `scripts/experiment_4/09_ai_prompt.py`, `10_verify_ai_claims.py` | Task 6: build the AI prompt; checks V1–V6 of the AI claims |
| `analysis/experiment_3/**`, `analysis/experiment_4/ai_claims*/` | All results |
| `docs/experiment_3_plan.md`, `docs/task6_ai_explanations.md`, `docs/ai_explanations/**` | Write-ups, prompt, 4 verbatim AI answers, claims log, verdicts |

Latest Experiment 3 numbers (30-epoch CNN) are also in `docs/final_results_and_writeup.md` (Part 5's file).

## The task (why it fixes Part 2's problem)

Classify a 200 or 500 bp window as **real** or a **k-let shuffle of itself**. A k-let shuffle keeps every k-letter word count exactly and destroys order above k (mono = 1 … penta = 5). Every genome supplies both classes, so lab, platform and lineage cancel by design. Train on Part 1's 80 training genomes, test on its 20 test genomes; no tuning.

**Built-in sanity check:** a k-mer model with k ≤ shuffle order *must* score exactly 0.500, because the counts are identical. All of them do (`analysis/experiment_3/kmer_ladder/results.csv`).

## Results

### 1. Effect of k (Task 1) — k-mer LR, 200 bp, test AUC
| Real vs | k=3 | k=4 | k=5 | k=6 |
|---|---|---|---|---|
| mono | 0.974 | 0.986 | 0.989 | 0.988 |
| di | 0.913 | 0.963 | 0.974 | 0.977 |
| tri | 0.500 | 0.861 | 0.918 | 0.935 |
| tetra | 0.500 | 0.500 | 0.750 | 0.826 |
| penta | 0.500 | 0.500 | 0.500 | **0.608** |

Information only appears at k > shuffle order, and fades fast: by the 5-let shuffle, 6-mers barely beat chance.

### 2. CNN vs word counts (Task 4) — 30 epochs, test AUC [95% CI]
| Length | Real vs | CNN | 6-mer LR |
|---|---|---|---|
| 200 | tri | 0.964 | 0.935 |
| 200 | tetra | 0.934 | 0.826 |
| 200 | **penta** | **0.913 [0.908, 0.918]** | **0.608** |
| 500 | penta | 0.971 | 0.770 |

### 3. What is the CNN seeing? (Task 5) — feature controls
| 200 bp, real vs penta | AUC |
|---|---|
| canonical 6-mer | 0.608 |
| strand-specific 8-mer (longer words) | 0.628 |
| **reading-frame features** (n ≤ 4 counted by codon phase, 1,020 features, linear) | **0.882** |
| CNN | 0.913 |

Longer words barely help; **counting short words by codon position recovers ~90% of the CNN's gain**. The "order" is mostly the period-3 rhythm of protein-coding genes.

### 4. Inside vs between genes (real vs tetra)
| Region | Length | 6-mer | strand 8-mer | frame n≤4 | CNN |
|---|---|---|---|---|---|
| Coding | 200 | 0.856 | 0.851 | **0.965** | 0.965 |
| Intergenic | 200 | 0.778 | **0.892** | 0.562 | 0.905 |

Inside genes, frame features = CNN. Between genes there's no frame, but specific longer words recover ~90% of the CNN's gain. Top 30 enriched 8-mers between genes: **11 REP palindromes, 6 tRNA D-arm, 5 tRNA T-arm, 8 unidentified**; 0 promoter boxes, RBS, Chi or terminators. Inside genes: no known elements.

### 5. Task 6 — AI explanations vs verified results
Same 11-observation prompt to ChatGPT, Gemini, Claude, DeepSeek (fresh chats, no files/web). 103 claims logged, each judged against a number.

| Tool | Claims | Supported | Wrong / not supported |
|---|---|---|---|
| Claude | 30 | 57% | 17% |
| Gemini | 32 | 44% | 25% |
| DeepSeek | 23 | 48% | 35% |
| ChatGPT | 18 | 44% | 39% |

- All four were right that the disease signal is confounding and that the CNN's extra is codon periodicity (V3: periods 2, 4, 5 stay at chance 0.51 vs 0.88 for period 3).
- Only Claude named the intergenic words exactly (REP + tRNA arms); DeepSeek's "CRISPR/promoter" was wrong.
- **The AIs found a real bug:** our nucleotide transformer ignored position (V1 — output constant, SD ≈ 0.0001), because positional embeddings started ~50× weaker than token embeddings.
- **Shared error:** all four read the top disease words' project R² (0.30–0.70) as "lab markers" — but the median over all 2,080 words is 0.65, so they're ordinary.
- Caveat to state: verdicts were drafted with Claude's help, which is also one of the tools; every verdict cites the deciding number.

## What to say (≈3–4 minutes)

1. "Part 2 showed the disease label is confounded by lab. So we asked a cleaner question: does DNA have grammar at all? We take a real window and shuffle it so every word count up to 5 letters is identical. If a model can still tell them apart, it's reading *order*."
2. "Sanity check first: word counts at k ≤ shuffle order score exactly 0.500 — they must, and they do. That shows the pipeline isn't leaking."
3. "Word counts fade: against the 5-letter shuffle, 6-mers get 0.61. A small CNN reading the raw letters gets 0.91. So there *is* order beyond words."
4. "What is it? Not longer words — 8-mers only reach 0.63. But if we count short words separately for each codon position, a linear model reaches 0.88. The grammar is mostly the three-letter rhythm of genes."
5. "Between genes there's no codon rhythm, and there the extra comes from specific words: REP palindromes and tRNA arms. So the AI learned real biology — just not disease biology."
6. "Task 6: we gave these findings to four AI tools and checked 103 claims. 44–57% held up. They agreed on the big picture, but agreement wasn't a guide to truth — all four shared the same wrong reasoning about R². And they did catch a real bug in our transformer."

## Questions you might get

- **Why 200/500 bp and not longer?** At ≥ 1 kb the task saturates (AUC ≈ 1.0 even for easy shuffles), so nothing can be compared. 100 bp was excluded because a 5-let shuffle keeps ~46% of positions.
- **Could the shuffle itself be detectable (an artefact)?** V2 checked: 0 of 45,000 shuffles were identical to their source, and the k ≤ order controls are exactly 0.5.
- **Why is the CNN better than k-mer LR?** It can learn position-dependent patterns (codon phase) and specific motifs; bag-of-words throws position away by construction.
- **How did you verify AI claims fairly?** Each claim was logged in `claims_log.csv` with the number that decides it; six new computational checks (V1–V6) were written for claims not covered by existing results.

## How to re-run

Genomes from Part 1 (`docs/SETUP.md` §1); GPU recommended for the CNN.

```bash
python scripts/experiment_3/01_build_shuffle_dataset.py --selftest
python scripts/experiment_3/01_build_shuffle_dataset.py --lengths 200 500 --per-genome 300 150 \
    --orders 1 2 3 4 5 --out-dir data/processed/experiment_3/ladder
python scripts/experiment_3/02_kmer_baselines.py --no-rf --lengths 200 500 \
    --data-dir data/processed/experiment_3/ladder --out-dir analysis/experiment_3/kmer_ladder
python scripts/experiment_3/03_cnn.py --epochs 30
python scripts/experiment_3/04_feature_controls.py --combined
python scripts/experiment_3/05_annotate_genes.py --workers 8
# coding / intergenic variants: 01 --region coding|intergenic, then 02/03/04 with per-region --out-dir
python scripts/experiment_3/06_intergenic_motifs.py

# Task 6 (after Part 4 has run; needs its transformer models and data/genomes/other/)
python scripts/experiment_4/09_ai_prompt.py
python scripts/experiment_4/10_verify_ai_claims.py --fasta data/genomes/other/*.fna \
    --names Pseudomonas Salmonella Bacillus Staphylococcus Mycobacterium Klebsiella \
    --transformer-dir analysis/experiment_4/transformer_fixed
```

## Handover → Part 4
"A CNN learns real order. What do the classic NLP tools — word frequencies, TF-IDF, word2vec, a transformer — learn when we treat DNA as text?"
