# Part 2 — Why 0.79 was too good to be true (confounding audit)

**Owner:** _Person 2_ · **Experiment:** 2 · **Brief task:** 5 — "is the model learning meaningful sequence patterns or simply memorizing superficial characteristics?"

**Your story in one line:** Every lab in our dataset sequenced only one class, so "which lab made this genome" predicts the label perfectly; once lab and lineage are held out together, Experiment 1's 0.79 falls to chance (~0.45), while removing the same number of genomes at random keeps 0.61–0.65.

---

## What you own (your zip)

| Path | What it is |
|---|---|
| `scripts/experiment_2/01_provenance_audit.py` | Label × metadata (project, centre, platform, assembler, N%, CheckM…) — no genomes needed |
| `scripts/experiment_2/02_project_detection_test.py` | Can 6-mers recognise the *lab*, ignoring the label? Leave-project-out HP/NHP |
| `scripts/experiment_2/03_lineage_audit.py` | Phylogroups (EzClermont), Mash distances, clusters, similarity-only kNN |
| `scripts/experiment_2/04_lineage_grouped_cv.py` | Grouped CV by project / cluster / phylogroup, purged schemes, **random-purge control** |
| `scripts/experiment_2/05_bacspad_v2_feasibility.py` | Can BacSPaD give a de-confounded *E. coli* set at all? |
| `analysis/experiment_2/**` | All outputs + `report.md` per step |
| `docs/EXPERIMENT_2.md` | Full findings write-up |

## What was done and found

### Step 01 — provenance audit
- **No BioProject contains both HP and NHP.** 0 of 50 projects are mixed → project ID predicts the label perfectly. Sequencing centre: 0 of 33 mixed.
- 33 of 50 NHP come from two projects (PRJNA624897: 26 genomes; PRJNA607650: 7, ABySS scaffolds with 14–22% N).
- Platform nearly separates the classes (ONT GridION, PacBio RSII → HP only; MiSeq+MinION, NextSeq → NHP only).
- Ambiguous bases: NHP mean 2.64% N vs HP 0.19% (p = 0.001) — these explain Experiment 1's 11 dropped all-N windows.
- CheckM completeness differs (median 99.985 vs 99.93, p ≈ 6e-6).

### Step 02 — can the model see the lab?
| Test | 6-mer | composition |
|---|---|---|
| A1 NHP: PRJNA624897 vs other NHP (label-free) | 0.859 | 0.586 |
| A2 NHP: ABySS project vs other NHP | 0.978 | 1.000 |
| B0 Experiment 1 random folds (reference) | 0.787 | 0.556 |
| B1 leave-project-out, HP vs NHP | 0.722 | 0.316 |

6-mers carry a strong **lab fingerprint** independent of the label. Composition's A2 = 1.0 is just the N-fraction detecting the high-N project.

### Step 03 — lineage
- 85/100 genomes sit in phylogroups containing both classes → lineage is a **weaker** confounder than lab (phylogroup–label Cramér's V 0.44, p = 0.015).
- Similarity-only kNN on Mash distance, same-project neighbours excluded: ~0.46–0.54 = chance.

### Step 04 — the decisive test: hold out lab and lineage *together*
| Scheme | Pooled AUC |
|---|---|
| G0 project held out | 0.718 |
| G2 phylogroup held out | 0.721 |
| **G4 phylogroup held out + same-project genomes purged from training** | **0.486** |
| G4 random-purge control (same counts removed at random, 9 runs) | 0.613 (0.554–0.666) |
| **G5 project held out + same-99%-cluster genomes purged** | **0.376** |
| G5 random-purge control | 0.648 (0.582–0.691) |

**Every random-purge run beats every targeted run.** Losing data costs ~0.07–0.11; losing the *specific* same-lab / related genomes costs everything. Each confounder alone can stand in for the other, which is why holding out only one barely dents the AUC.

### Step 05 — can BacSPaD fix it?
No. Among 608 HP + 83 NHP *E. coli*, **0 projects contain both classes**; NHP sit in only 15 projects (top 2 = 67%). After quality filters and a per-project cap, ~23 NHP remain. → The team chose to (a) switch to a within-genome task (Part 3) and (b) later find a same-lab dataset (Part 5).

## What to say (≈3 minutes)

1. "Part 1 got 0.79. Before believing it we asked: what else differs between the two classes besides pathogenicity?"
2. "Answer: almost everything about *how* the genomes were made. Not a single sequencing project in our data contains both classes. So 'which lab' is a perfect predictor of the label."
3. "We proved the model sees the lab: with labels thrown away, 6-mers tell one lab's genomes from another's at 0.86–0.98 AUC."
4. "Holding out labs alone only drops 0.79 to 0.72; holding out lineage alone, 0.72. That's because each can stand in for the other. Holding out both together: **0.49 and 0.38 — chance**."
5. "The key control: if we delete the same number of genomes at random, the model keeps 0.61–0.65. So the collapse isn't from having less data. It's from removing the shortcut."
6. "And we checked whether BacSPaD could ever fix this: zero projects with both classes. So the answer to Task 5 on this data is: the model memorised superficial characteristics — lab and lineage — not pathogenicity."

## Questions you might get

- **Why do some AUCs go below 0.5 (e.g. 0.38)?** Small, uneven groups: pooling predictions across very different folds can invert the AUC. A label-permutation null on the same scheme ranges 0.42–0.63, so below-0.5 values are within the artefact range, not "inverse signal".
- **Does this prove there's no pathogenicity signal in DNA?** No. It shows *this dataset* can't detect one independently of lab and lineage. Part 5 tests a dataset without the lab confound.
- **Why was scheme G3 dropped?** "Same project OR same cluster" chained 59 of 80 genomes into one group — not a usable CV split.
- **What's a random-purge control?** In each fold we remove the same number of HP and NHP training genomes as the targeted purge, but chosen at random. It separates "less data" from "removed the confounder".

## How to re-run

Needs Part 1's features (`docs/SETUP.md` §3). Step 03 needs `mash` + `ezclermont==0.7.0`; step 05 needs the BacSPaD CSV.

```bash
python scripts/experiment_2/01_provenance_audit.py
python scripts/experiment_2/02_project_detection_test.py --repeats 5
python scripts/experiment_2/03_lineage_audit.py --threads 4
python scripts/experiment_2/04_lineage_grouped_cv.py
python scripts/experiment_2/05_bacspad_v2_feasibility.py
```

## Handover → Part 3
"The disease label is confounded. So change the question: is there grammar in DNA *at all* — order a model can learn beyond word counts? Use a task where every genome supplies both classes, so lab and lineage cancel."
