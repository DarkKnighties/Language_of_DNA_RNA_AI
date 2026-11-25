# Experiment 3 — Real vs shuffled DNA (plan + results, updated 2026-11-21)

## Headline
Real E. coli DNA is distinguishable from shuffles that preserve every k-mer count up to k=5. A small CNN on raw sequence detects this far better than k-mer counts (200 bp, 5-let shuffle: 0.90 vs 0.61). **About 92–93% of the CNN's advantage is recovered by a 1,020-feature linear model on reading-frame (codon-phase) word counts; longer or strand-specific words recover very little.** The "order beyond 5-mers" is mostly period-3 codon structure of protein-coding genes. Representation (the right inductive bias) matters more than model capacity.

## Decision
After Experiment 2 showed the HP/NHP signal is lab + lineage confounding and BacSpad cannot supply a de-confounded E. coli set (0 projects with both classes; see `experiment_2_provenance_findings.md`), the user chose **option 3: within-genome tasks**. Constraints from the user: keep the project short; the focus is the AI/ML part (representations, PCA, models), not more data curation. HP/NHP becomes a documented negative result.

## Question
Does genomic DNA carry ordered structure beyond its low-order statistics — up to what order — and how much sequence / which representation does a model need to detect it?

## Task
Classify a window as real vs a shuffled copy of the same window. A k-let shuffle keeps every k-mer count exactly and destroys order above k (mono = 1, di = 2, tri = 3, tetra = 4, penta = 5; Euler-path shuffle with Wilson's algorithm, as in uShuffle). Every genome supplies both classes, so lab, platform and lineage cancel by design. Train on Experiment 1's 80 training genomes, test on its 20 test genomes; protocol fixed, no tuning.

## Scripts (scripts/experiment_3/)
1. `01_build_shuffle_dataset.py` — samples A/C/G/T-only windows per genome and writes real + shuffles. `--orders` picks the ladder, `--out-dir` the folder. Selftest checks every shuffle preserves its k-mer counts.
2. `02_kmer_baselines.py` — canonical k-mer frequencies k = 1…6, LR (and optional RF), test AUC with genome-bootstrap CI, PCA plots, `auc_vs_k.png`. Sanity check: AUC must be exactly 0.5 for every k ≤ shuffle order.
3. `03_cnn.py` — small dilated 1D CNN on one-hot sequence (3 conv layers, 64 channels, receptive field ~57 bp, max+mean pooling), RC augmentation, early stopping on 10 validation genomes, test on the 20 test genomes; compared with 6-mer LR.
4. `04_feature_controls.py` — H1 longer / strand-specific words (sparse strand-specific k-mer LR, k = 6, 7, 8); H2 reading-frame periodicity (n-mer counts n ≤ 4 by codon phase, sorted across phases, 1,020 features). Selftest: frame features detect codon-structured sequence vs its 3-let shuffle (AUC 1.0) and stay at chance on i.i.d. vs mono shuffle (0.512).

## Result 1 — mono/di shuffles (2026-11-20, LR, test AUC)

| Task | Length | k=1 | k=2 | k=3 | k=4 | k=5 | k=6 |
|---|---|---|---|---|---|---|---|
| real vs di | 200 | 0.500 | 0.500 | 0.922 | 0.965 | 0.976 | 0.980 |
| real vs di | 1000 | 0.500 | 0.500 | 0.997 | 1.000 | 1.000 | 1.000 |
| real vs di | 5000 | 0.500 | 0.500 | 1.000 | 1.000 | 1.000 | 1.000 |
| real vs mono | 200 | 0.500 | 0.927 | 0.977 | 0.988 | 0.991 | 0.992 |
| real vs mono | 1000 | 0.500 | 0.994 | 1.000 | 1.000 | 1.000 | 1.000 |
| real vs mono | 5000 | 0.500 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |

Task saturates at ≥1 kb → shuffle ladder on 200/500 bp (100 bp excluded: a 5-let shuffle keeps ~46% of positions there).

## Result 2 — shuffle ladder, k-mer LR (2026-11-20, test AUC; 300 × 200 bp and 150 × 500 bp windows per genome)

| Task | Length | k=3 | k=4 | k=5 | k=6 |
|---|---|---|---|---|---|
| real vs mono | 200 | 0.974 | 0.986 | 0.989 | 0.988 |
| real vs di | 200 | 0.913 | 0.963 | 0.974 | 0.977 |
| real vs tri | 200 | 0.500 | 0.861 | 0.918 | 0.935 |
| real vs tetra | 200 | 0.500 | 0.500 | 0.750 | 0.826 |
| real vs penta | 200 | 0.500 | 0.500 | 0.500 | 0.608 |
| real vs mono | 500 | 0.997 | 0.999 | 0.999 | 0.999 |
| real vs di | 500 | 0.984 | 0.995 | 0.997 | 0.995 |
| real vs tri | 500 | 0.500 | 0.961 | 0.984 | 0.983 |
| real vs tetra | 500 | 0.500 | 0.500 | 0.893 | 0.943 |
| real vs penta | 500 | 0.500 | 0.500 | 0.500 | 0.770 |

All sanity checks exactly 0.500 for k ≤ shuffle order.

## Result 3 — CNN vs 6-mer LR (2026-11-21; RTX 5050, torch 2.11 cu128; ~0.45 min per model)

| Length | Task | CNN test AUC [95% CI] | 6-mer LR | Gap |
|---|---|---|---|---|
| 200 | real vs tri | 0.953 [0.951, 0.955] | 0.935 | +0.02 |
| 200 | real vs tetra | 0.923 [0.920, 0.926] | 0.826 | +0.10 |
| 200 | real vs penta | 0.904 [0.899, 0.909] | 0.608 | +0.30 |
| 500 | real vs tri | 0.984 [0.982, 0.986] | 0.983 | +0.00 |
| 500 | real vs tetra | 0.964 [0.959, 0.968] | 0.943 | +0.02 |
| 500 | real vs penta | 0.962 [0.958, 0.965] | 0.770 | +0.19 |

All six models ran the full 15 epochs with validation AUC still rising → lower bounds. Penta-200 reproduced (0.902 / 0.904).

## Result 4 — feature controls (2026-11-21, LR, test AUC)

| Length | Task | canonical 6-mer | strand 6-mer | strand 7-mer | strand 8-mer | frame n≤4 | CNN |
|---|---|---|---|---|---|---|---|
| 200 | tri | 0.935 | 0.932 | 0.924 | 0.930 | 0.947 | 0.953 |
| 200 | tetra | 0.826 | 0.821 | 0.809 | 0.822 | 0.894 | 0.923 |
| 200 | penta | 0.608 | 0.604 | 0.621 | 0.628 | **0.882** | 0.904 |
| 500 | tri | 0.983 | 0.985 | 0.989 | 0.990 | 0.989 | 0.984 |
| 500 | tetra | 0.943 | 0.933 | 0.944 | 0.956 | 0.950 | 0.964 |
| 500 | penta | 0.770 | 0.760 | 0.771 | 0.826 | **0.947** | 0.962 |

Share of the CNN's gain over canonical 6-mer LR recovered (penta): frame features 93% (200 bp) / 92% (500 bp); strand 8-mers 7% / 29%. Tetra: frame 70% / 33%, 8-mer −4% / 62%.

- **H1 rejected at 200 bp**: strand-specific and longer words add almost nothing (penta 0.60 → 0.63). Strand merging was not hiding the signal (strand 6-mer ≈ canonical 6-mer).
- **H2 supported**: a linear model on codon-phase word counts nearly matches the CNN, with 1,020 features vs 65,536 for 8-mers.
- At 500 bp, longer words help more (8-mers recover 29% on penta, 62% on tetra): with more sequence, 8-mer counts become estimable and partly capture codon-pair/oligo structure.
- Residual CNN advantage: ~0.02 AUC (200 bp penta), ~0.015 (500 bp penta), ~0.03 (200 bp tetra). Not explained by either control; small.
- Interpretation: the strongest "grammar-like" order in E. coli DNA at these scales is the period-3 reading frame imposed by the genetic code — position-dependent usage, not a bigger vocabulary. The CNN learns it without being told about codons.

## Validation of the ladder (synthetic)
On genomes generated by an order-3 Markov chain, the ladder detects the 3-let shuffle (AUC 1.0 from k=4) and nothing beyond (4-let and 5-let at chance). It recovers the generating order.

## Possible remaining steps (keep short)
- Optional: CNN `--epochs 30` (validation AUC still rising) to firm up the residual gap.
- Optional: combined model frame + strand 8-mer, to see if the two together close the residual gap.
- Write-up of Experiments 2 and 3.

## Remaining Experiment 2 loose ends
- Short write-up of Experiment 2(a) as a negative result.
- Near-identical genome pair check (Mash d=0).
