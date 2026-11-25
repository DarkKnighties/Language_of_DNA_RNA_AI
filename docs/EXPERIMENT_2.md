# Experiment 2 — Provenance audit findings (2026-11-16, updated 2026-11-20)

Source: `scripts/experiment_2/01_provenance_audit.py` over `ecoli_100_manifest.csv` and window inventories. No genome files needed. Outputs in `analysis/experiment_2/provenance/`. Re-run 2026-11-16 on branch `experiment-2-confounding`; numbers reproduced.

## Headline (after steps 01–05)
On the current 100-genome dataset, **the 6-mer HP/NHP signal does not survive holding out lab and lineage together.** Each alone barely dents it (~0.72); both together drop it to chance (~0.45), while removing the same number of genomes at random keeps 0.61–0.65. Experiment 1's 0.79 is best read as lab/pipeline fingerprint plus lineage, each able to stand in for the other. This does not prove there is no pathogenicity signal — it shows this dataset cannot detect one independently of those confounders.

**Step 05: BacSpad cannot fix this for E. coli.** No BioProject in BacSpad contains both HP and NHP E. coli, so lab identity will always predict the label. Only 83 NHP exist, in 15 projects (top 2 = 67%). After quality filters and a per-project cap of 3, ~23 NHP remain; ~25 HP/NHP pairs can be matched within ST with one genome per project. The direction of the project needs a decision (see "Options").

## Key finding: label is confounded with data source
- **No BioProject contains both HP and NHP genomes.** Project ID alone predicts the label perfectly (0 mixed levels out of 50).
- Sequencing centre is also fully separating (0 mixed out of 33 levels).
- 33/50 NHP come from two projects: PRJNA624897 (26, Santa Clara commensal cohort, Illumina MiSeq + ONT MinION, Unicycler) and PRJNA607650 (7, Illumina NextSeq, ABySS).
- Sequencing platform almost separates the classes: ONT GridION (7) and PacBio RSII (3) are HP only; MiSeq+MinION (26) and NextSeq (7) are NHP only. Cite `platform_raw`, not the coarse `platform_tech` (which hides the split).
- Ambiguity: NHP mean 2.64% N vs HP 0.19% (p=0.001). The PRJNA607650 ABySS scaffolds hold 14–22% N. These account for the **11 excluded NHP windows**. They are scaffolding artifacts, not biology. 13 contigs ≥1% N overall (11 NHP genomes, 2 HP) — the "11 genomes" count is a coincidence, not the same 11.
- **CheckM completeness differs:** median 99.985 HP vs 99.93 NHP (Mann–Whitney p≈6e-6). Another assembly-quality difference. Contamination does not differ (p=0.38).
- Minor: HP genomes carry slightly more contigs/plasmids (p≈0.05 / 0.03). N50, length, GC, depth, years do not differ.
- MLST lineage is also skewed (ST131/410/405 mostly HP; ST10/38/1193 mostly NHP), but less sharply than source.
- Fallback genomes: 7 HP, 1 NHP, all in train.
- Train/test split is balanced on label (sanity check passes).

Note: Cramér's V is inflated with many sparse levels at n=100. The plain counts above are the evidence.

## Item 5 (tuning leakage): resolved, no leak
`05_train_baseline_models.py` fits StandardScaler inside a Pipeline per fold, and C is left at the default (never tuned). RF hyperparameters are fixed.

## Step 02 — Project detection test (2026-11-16)
Script: `scripts/experiment_2/02_project_detection_test.py --repeats 5`. Outputs in `analysis/experiment_2/project_detection/`. Same model as Exp 1 (scaler + LR liblinear, default C, equal genome weight, mean window score). 80 train genomes, 4037 windows.

Genome-level ROC-AUC, mean ± sd over 5 seeds:

| Test | 6-mer | composition |
|---|---|---|
| A1 NHP: PRJNA624897 vs other NHP (label-free) | 0.859 ± 0.045 | 0.586 ± 0.044 |
| A2 NHP: PRJNA607650 (ABySS) vs other NHP | 0.978 ± 0.007 | 1.000 |
| A3 HP: PRJNA836696 vs other HP | 0.239 ± 0.046 | 0.793 ± 0.026 |
| B0 Exp 1 random folds (reference) | 0.787 | 0.556 |
| B1 leave-project-out HP vs NHP | 0.722 ± 0.011 | 0.316 ± 0.058 |

Reading:
- B0 reproduces Exp 1 (0.787 vs 0.788), so the setup matches.
- **6-mers carry a strong project fingerprint** (A1, A2), independent of the label.
- Most of the HP/NHP signal survives leave-project-out alone: 0.787 → 0.722.
- Composition A2 = 1.0 is `ambiguous_fraction` detecting the high-N ABySS project. Composition has no transferable HP/NHP signal.
- AUCs well below 0.5 (6-mer A3 0.24, composition B1 0.32) are most likely the known small-group CV artefact, not real inverse signal. A3 has only 5 target genomes.
- PRJNA836696 = 5 HP genomes, all ONT GridION, plasmid-rich (mean 5 plasmids vs 3), 0% N — explains why composition picks it out.

## Step 03 — Lineage audit (2026-11-16)
Script: `scripts/experiment_2/03_lineage_audit.py --threads 4` (EzClermont 0.7.0 — 1.0.0 is broken on PyPI; Mash 2.3, k=21, s=10000). Outputs in `analysis/experiment_2/lineage/`. All 100 genomes.

Phylogroup vs label:

| Phylogroup | HP | NHP |
|---|---|---|
| B2 | 11 | 18 |
| A | 14 | 14 |
| B1 | 9 | 5 |
| D | 4 | 6 |
| C | 6 | 0 |
| E | 4 | 0 |
| F | 1 | 3 |
| G | 0 | 1 |
| U (untyped) | 0 | 2 |
| cryptic | 1 | 0 |
| EC_control_fail | 0 | 1 |

- **Lineage is a much weaker confounder than project.** 85/100 genomes sit in phylogroups that contain both classes. Phylogroup–label Cramér's V 0.44, permutation p=0.015. C and E are HP-only (10 genomes).
- Clusters: ~99.5% ANI → 71 clusters (56 singletons); ~99% → 45 (27 singletons); ~98% → 7; ~97% → 3. 98%/97% are too coarse to group by.
- Mash distance min 0.0000 → at least one near-identical pair exists; to check.
- Santa Clara (PRJNA624897, 26 NHP) is diverse, not clonal: B2 12, D 6, A 2, B1 2, F 2, G 1, U 1. ABySS project PRJNA607650: A 6, B1 1. Most NHP B2 genomes are Santa Clara.
- Odd typings (all within Mash 4.2% of the rest, so all E. coli; kept, flagged): ECOLI_064 cryptic (HP), ECOLI_079 EC_control_fail (NHP, PRJNA566431, CheckM 97.98), ECOLI_069 and ECOLI_075 U (NHP).

**Similarity-only kNN on Mash distance (leave-one-out), ROC-AUC:**

| Genomes | Same-project neighbours | k=1 | k=3 | k=5 |
|---|---|---|---|---|
| all 100 | allowed | 0.670 | 0.796 | 0.741 |
| all 100 | excluded | 0.560 | 0.619 | 0.542 |
| train 80 | allowed | 0.638 | 0.668 | 0.641 |
| train 80 | excluded | 0.537 | 0.543 | 0.459 |

- With same-project neighbours excluded, genome similarity alone is at chance (~0.46–0.54), while the 6-mer model gets 0.722 under leave-project-out. The 6-mer signal is not simply "nearest relative has the same label" — but see step 04: it does depend on lab + lineage jointly.

## Step 04 — Lineage-grouped CV (2026-11-16 to 2026-11-20)
Script: `scripts/experiment_2/04_lineage_grouped_cv.py`. Outputs in `analysis/experiment_2/lineage_cv/` (full run backed up to `lineage_cv_full_run1/`). 6-mer LR, 80 training genomes. Mean ± sd over 3 seeds.

| Scheme (held out together) | Pooled AUC | Mean per-fold AUC |
|---|---|---|
| G0 project | 0.718 ± 0.007 | 0.768 ± 0.019 |
| G1 99% Mash cluster | 0.641 ± 0.037 | 0.682 ± 0.041 |
| G2 phylogroup | 0.721 ± 0.013 | 0.786 ± 0.031 |
| G3 project-or-cluster components | 0.266 — invalid | 0.543 ± 0.101 |
| **G4 phylogroup, same-project genomes purged from training** | **0.486 ± 0.005** | **0.435 ± 0.032** |
| G4 random-purge control (same HP/NHP counts removed at random; 9 runs) | 0.613 ± 0.035 (0.554–0.666) | 0.637 ± 0.098 |
| **G5 project, same-99%-cluster genomes purged from training** | **0.376 ± 0.064** | **0.459 ± 0.052** |
| G5 random-purge control (9 runs) | 0.648 ± 0.034 (0.582–0.691) | 0.686 ± 0.046 (0.613–0.759) |
| W_A inside phylogroup A (10 HP / 10 NHP), grouped by project | 0.497 ± 0.025 | — |
| W_B2 inside B2 (11 HP / 16 NHP), grouped by project | 0.720 ± 0.022 | — |

Null (one seed, G3, 10 label permutations): 0.516 ± 0.057, range 0.42–0.63.

Training HP:NHP per fold after G4 purge ranged 23:16 to 25:8; after G5 purge roughly balanced (15:24 to 26:29). The random control removes the same HP and NHP counts per fold, so it also controls class imbalance.

Reading:
- G3 is unusable: "same project OR same 99% cluster" chains 59/80 genomes into one component; pooling across very different folds inverts the AUC. Replaced by purged schemes G4/G5. Per-fold AUC added.
- **Confounding confirmed.** Random removal costs ~0.07–0.11 AUC (data loss). Removing the specific same-lab / related genomes costs much more and lands at chance. Every random-purge run scores above every targeted run on pooled AUC (G4: 0.554 min vs 0.492 max; G5: 0.582 vs 0.446).
- W_A at chance: inside phylogroup A, with projects held apart, no HP/NHP signal.
- W_B2 0.72: likely B2 sub-lineage (ExPEC STs vs commensal B2) plus Santa Clara dominating B2 NHP. Not independent evidence.
- Below-0.5 values are within the small/uneven-group CV artefact range; not inverse signal.

## Step 05 — BacSpad dataset-v2 feasibility, metadata only (2026-11-20)
Script: `scripts/experiment_2/05_bacspad_v2_feasibility.py`. Outputs in `analysis/experiment_2/v2_feasibility/`. Source: `data/raw/bacspad/Genomes_labeled.csv` (6039 rows).

E. coli with HP/NHP label: **608 HP, 83 NHP**.

Quality tiers (cumulative):

| Tier | HP | NHP | HP projects | NHP projects | Current 100 passing |
|---|---|---|---|---|---|
| T0 all | 608 | 83 | 188 | 15 | 91 |
| T1 has assembly accession | 527 | 82 | 167 | 14 | 84 |
| T2 CheckM compl ≥99, contam ≤2 | 500 | 69 | 161 | 13 | 72 |
| T3 single chromosome | 499 | 69 | 160 | 13 | 72 |
| T4 contigs ≤10 | 495 | 68 | 159 | 13 | 71 |

- **Projects containing both classes: 0.** Lab identity predicts the label in any BacSpad E. coli dataset.
- NHP in 15 projects; top 2 hold 67%.
- Per-project caps (T2): cap 1 → 13 NHP; cap 2 → 19; cap 3 → 23; cap 5 → 31; cap 10 → 40. HP is never limiting (161+ projects).
- ST overlap (T2): 18 STs contain both classes, holding 36 NHP and 172 HP. Matchable HP/NHP pairs within ST: 35; with one genome per project per ST: 25. Top shared STs (T0): ST10 9/10, ST95 17/7, ST38 40/3, ST69 21/3, ST1193 10/3, ST73 8/3, ST648 10/2, ST131 70/1.
- Platform technology (HP/NHP): Illumina+ONT 109/56, PacBio 217/4, ONT 138/9, Illumina 68/11, Illumina+PacBio 56/1. Only Illumina+ONT hybrid is reasonably shared; PacBio is almost all HP.
- Only 91 of the current 100 matched by genome_id at T0 — unexplained (possibly ID formatting); 28 of the current 100 fail the T2 quality filter.

## Options for the next phase (decision pending, 2026-11-20)
1. **Small matched HP/NHP v2 inside BacSpad.** ~23–31 NHP (cap 3–5 per project, T2) matched 1:1 to HP by ST and platform technology, HP drawn from many labs. ~50–60 genomes. Lab confound diluted (13 NHP labs) but not removed; low power.
2. **Bring in outside data with within-study pairs.** Studies that sequenced pathogenic and commensal isolates in the same lab/pipeline remove the lab confound by design. Requires sourcing (EnteroBase/NCBI) and own labelling criteria — bigger scope change.
3. **Change the task to within-genome comparisons** for the DNA-as-language question (e.g. coding vs non-coding, chromosome vs plasmid windows, shuffled-vs-real controls). Every genome contains both classes, so lab and lineage cancel by design. HP/NHP becomes a secondary, clearly scoped negative result.

## Decision
Same repo. Experiment 1 stays frozen as the "naive" baseline. Experiment 2(a) — quantify the confounding on the current data — is **done**. Step 05 shows BacSpad alone cannot supply a lab-deconfounded E. coli HP/NHP dataset. Choice between options 1–3 pending with the user.

## Status
- [x] Step 01 provenance audit.
- [x] Step 02 project-detection test.
- [x] Step 03 lineage audit.
- [x] Step 04 lineage-grouped CV + random-purge control.
- [x] Step 05 BacSpad v2 feasibility.
- [ ] Choose direction (options 1–3).
- [ ] Near-identical genome pair check (Mash d=0) — pending.
- [ ] Write-up of Experiment 2(a).
