# Task 7 — Can the model "read" DNA?

> *"If DNA/RNA is a four-letter language, can an AI learn enough of its grammar, vocabulary and context
> to recognize sequence patterns associated with disease?"*

**Answer.** It learns real grammar, but not grammar of disease. Our models picked up genuine structure
in *E. coli* DNA — the three-letter rhythm of genes, repeated palindromes and tRNA motifs between genes —
and that knowledge transfers to other bacteria. But every apparent disease signal we found was mostly
a fingerprint of how and where genomes were sequenced. When the lab was removed by design, DNA sequence
added about **0.03 AUC** beyond six assembly-quality numbers: real and reproducible, far too small to call
reading.

## What the AI learned

| Evidence | Number | Part |
|---|---|---|
| Real DNA vs shuffles that keep every 5-letter word count: a CNN tells them apart | 0.913 (6-mer LR: 0.608) | 3 |
| That extra is mostly codon phase: short words counted by reading frame, linear model | 0.882 (~90% of CNN's gain) | 3 |
| Between genes: enriched words are REP palindromes and tRNA D/T-arms | 22 of top 30 8-mers | 3 |
| The CNN's learned space separates real vs shuffled; word-count/word2vec spaces don't | 0.745 vs 0.50 | 4 |
| word2vec puts synonymous codons together (within codon boxes) | AUC 0.723 | 4 |
| CNN works on 6 unseen species, tracking codon-style (GC3) similarity | 0.73–0.97, ρ = 1.0 | 4 |
| CTAG is avoided (O/E 0.29), frame-independently | — | 4, 3 (V4) |

## What it did not learn

| Evidence | Number | Part |
|---|---|---|
| 6-mer HP/NHP AUC on random folds looked strong | 0.788 | 1 |
| No sequencing project contains both classes; 6-mers recognise the lab without labels | 0 / 50 mixed; 0.86–0.98 | 2 |
| Hold out lab + lineage together → chance; random removal of same genomes keeps signal | 0.38–0.49 vs 0.61–0.65 | 2 |
| Under lab + lineage hold-out, 39 representation × model cells are at the level of pure noise | 1 cell > noise 95th pct (≈2 expected) | 4 |
| Disease "words" are no more numerous than a project-level null produces; none class-exclusive | 41 vs null 95th 71 | 4 |
| Transformers learn word counts, not order (6-mer tokens ≈ LR; nucleotide tokens at chance) | 0.60 / 0.51 vs CNN 0.91 | 4 |
| Same-lab avian cohort: six assembly numbers beat 2,080 6-mers under lineage grouping | 0.660 vs 0.603 | 5 |
| …but 6-mers add on top of metadata, under ST and Mash-cluster grouping | +0.027 to +0.036, p 0.0003–0.048 | 5 |
| Composition-scale words (k=3, k=4) add nothing on top of metadata | Δ ≈ 0.00 | 5 |
| AI tools explaining our results: about half their claims held up; consensus was not a guide to truth | 44–57% supported | 3 |

## Three lessons for "AI on a non-traditional data type"

1. **A model that scores well may be reading the label's paperwork.** In DNA the paperwork is lab,
   platform, assembler and lineage. Grouped cross-validation plus a random-purge control is what exposed it.
2. **Representation beats capacity.** A 1,020-feature linear model with the right inductive bias
   (codon phase) recovered ~90% of a CNN's advantage; a transformer with the wrong one learned nothing.
3. **Every claim needs a control that must fail.** Shuffles with k ≤ order must give exactly 0.5; noise
   features, label permutations and project-level nulls calibrated every disease number. The one null
   that was too weak (Exp 5 step 07) certified a negative effect as "real" — a cautionary result in itself.

## Limits

- Bacterial DNA only, mostly *E. coli*; no RNA-specific data.
- Two definitions of pathogenic (BacSPaD human HP/NHP; avian clinical infection vs carriage).
- Flock could not be held out in the avian cohort; Mash clusters are the closest proxy.
- Windows inherit genome labels (weak supervision); a disease signal confined to a few genes
  (e.g. virulence plasmids) would be diluted.

## Where each piece lives

Parts 1–5 guides in `docs/team/`; experiment write-ups in `docs/EXPERIMENT_2.md`,
`docs/experiment_3_plan.md`, `docs/final_results_and_writeup.md`, `docs/EXPERIMENT_4.md`,
`docs/task6_ai_explanations.md`, `docs/EXPERIMENT_5.md`; summary PDF `docs/dna_project_summary.pdf`.
