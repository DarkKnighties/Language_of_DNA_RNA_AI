# Final results and write-up (2026-11-21)

Write-up (Claude doc, editable, exports to Word/PDF): https://claude.ai/artifact/KUPo85XYssatrzKv3QVFJx — "Is DNA a language? Confounding, shuffle ladders and codon structure in E. coli genomes". Written as a concise research-style project report (audience not specified by the user; reshape if it is for a course or supervisor). Includes the coding vs intergenic extension, the motif step, and updated abstract, discussion and limitations. **Project complete apart from committing.**

These numbers supersede the 15-epoch CNN numbers in `experiment_3_plan.md`.

## CNN, 30 epochs (analysis/experiment_3/cnn; 15-epoch run kept in cnn_15ep)

| Length | Real vs | CNN test AUC [95% CI] | 6-mer LR |
|---|---|---|---|
| 200 | 3-let | 0.964 [0.961, 0.966] | 0.935 |
| 200 | 4-let | 0.934 [0.932, 0.937] | 0.826 |
| 200 | 5-let | 0.913 [0.908, 0.918] | 0.608 |
| 500 | 3-let | 0.990 [0.988, 0.991] | 0.983 |
| 500 | 4-let | 0.975 [0.972, 0.979] | 0.943 |
| 500 | 5-let | 0.971 [0.967, 0.974] | 0.770 |

## Feature controls with combined model (analysis/experiment_3/feature_controls; earlier run in feature_controls_v1)

| Length | Real vs | canonical 6-mer | strand 8-mer | frame n≤4 | frame + strand 8-mer | CNN (30 ep) |
|---|---|---|---|---|---|---|
| 200 | 3-let | 0.935 | 0.930 | 0.947 | 0.965 | 0.964 |
| 200 | 4-let | 0.826 | 0.822 | 0.894 | 0.918 | 0.934 |
| 200 | 5-let | 0.608 | 0.628 | 0.882 | 0.860 | 0.913 |
| 500 | 3-let | 0.983 | 0.990 | 0.989 | 0.996 | 0.990 |
| 500 | 4-let | 0.943 | 0.956 | 0.950 | 0.985 | 0.975 |
| 500 | 5-let | 0.770 | 0.826 | 0.947 | 0.964 | 0.971 |

Frame features recover ~90% (200 bp) and ~88% (500 bp) of the CNN's gain over canonical 6-mers on the 5-let task.

## Extension: inside genes vs between genes (2026-11-21)
Scripts: `05_annotate_genes.py` (pyrodigal 3.7.1, single-genome mode, table 11; regions in `data/processed/experiment_3/genes/regions.csv.gz`), then `01 --region coding|intergenic` (caps: genes > 12 kb dropped = 149 regions / 1.5% coding bp; intergenic > 1.5 kb dropped = 1,902 regions / 7.1% intergenic bp), `02`, `03 --tasks tri tetra --epochs 30`, `04` with per-region folders (`kmer_coding`, `cnn_coding`, `controls_coding`, and `_intergenic`). 300 × 100 bp and 200 × 200 bp windows per genome per region; shuffles mono–tetra.

Gene maps: median 4,894 genes/genome [4,221–5,882], coding 87.4% [84.5–90.6%]; intergenic stretches ≥100 bp median 1,940/genome, ≥200 bp 1,050.

Test AUC, real vs 4-let shuffle (the clean test: frame features hold only ≤4-mers, so here they can score only through codon phase):

| Region | Length | canonical 6-mer | strand 8-mer | frame n≤4 | CNN |
|---|---|---|---|---|---|
| Coding | 100 | 0.716 | 0.694 | 0.849 | 0.907 |
| Coding | 200 | 0.856 | 0.851 | 0.965 | 0.965 |
| Intergenic | 100 | 0.680 | 0.774 | 0.530 | 0.813 |
| Intergenic | 200 | 0.778 | 0.892 | 0.562 | 0.905 |

- Inside genes: frame features = CNN at 200 bp; ~70% of the CNN's gain at 100 bp. Longer words add nothing.
- Between genes: no reading-frame rhythm; strand-specific 8-mers recover ~90% (200 bp) / ~70% (100 bp) of the CNN's gain.
- Order weaker between genes (CNN 0.905 vs 0.965) but far from absent. My prior prediction (order mostly disappears between genes) was wrong.

## Motif step (2026-11-21): `06_intergenic_motifs.py`
8-mer counts (merged with reverse complement) in real 200 bp windows vs their 4-let shuffles; top 30 by log2((real+1)/(shuffled+1)), min real count 30; matched against known E. coli elements (script updated afterwards to include tRNA D-arm and T-arm consensuses — rerun gives the same top words with tRNA labels).

Between genes, top 30: **REP palindromes 11, tRNA D-arm 6, tRNA T-arm 5, unidentified 8**; promoter boxes, RBS, terminator poly-T, Chi, ERIC: 0. Examples: GATGCGGC 824 vs 182 (REP); CTGAGCTA 691 vs 111 (tRNA D-arm); ATTCGAAC 516 vs 99 (tRNA T-arm); unidentified mostly rarer (35–217), several contain CTAG.
Inside genes: none of top 30 match; max log2 enrichment 2.04 vs 2.89 between genes; counts mostly < 200.
tRNA genes are in the "between genes" pile because Prodigal predicts protein genes only.

## Near-identical genomes (checked 2026-11-21; Mash distance < 0.001)
- ECOLI_014 / ECOLI_074 — HP, both train, PRJNA769291
- ECOLI_032 / ECOLI_048 — HP, both test, PRJNA528413
- ECOLI_066 (test) / ECOLI_093 (train) — NHP, PRJNA607650 — only pair crossing the split; noted in the report.

## Remaining
- Commit and push all scripts/outputs (rerun 06 once with the updated script so analysis/ matches the report).
- Possible future work (in the report): tRNA/rRNA annotation as its own pile; low-coding-density genome; cross-species transfer; CNN filter inspection.
