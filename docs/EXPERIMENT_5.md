# Experiment 5 — Same-lab pathogenic vs non-pathogenic (avian *E. coli*)

Consolidates the Experiment 5 plan, provenance findings and results (2026-11-24 → 11-25), plus the
later steps 09–10 and the k=3/4 and all-country checks. Scripts: `scripts/experiment_5/`.
Outputs: `analysis/experiment_5/`.

## Why

Experiment 2: the BacSPaD HP/NHP signal does not survive holding out lab and lineage together
(0.79 → ~0.45), and BacSPaD *cannot* be fixed — no BioProject contains both HP and NHP *E. coli*.
Experiment 5 removes the lab confound **by construction**: both classes sequenced by one lab, on one
platform, with one assembler. The brief names no organism or database and leaves "disease-causing"
to us, so changing the dataset is within scope; the definition used is stated below.

## Dataset

Mageiros et al. 2021, *Nat Commun* 12:765 — 568 avian *E. coli*. Single-lab BioProject **PRJNA592536**
(Illumina MiSeq, Nextera XT, SPAdes 3.10.0).

- **Label = `Population`:** *Infection* = isolated from liver, blood, bone marrow, heart or peritoneum
  of a bird with systemic infection (APEC); *Asymptomatic* = faeces of a healthy bird. A per-isolate
  clinical observation, unlike BacSPaD's literature label. (Values carry trailing spaces — normalised.)
- **Sources:** Springer supplementary `41467_2021_20988_MOESM4_ESM.xlsx` (metadata) and `MOESM7`
  (assembly stats); assemblies from Figshare doi 10.6084/m9.figshare.12011811 (six tars, ~3 GB,
  md5-verified; `01c_fetch_assemblies.sh`). PMC returns 403 to wget — use Springer.

**Confounders are mixed this time** (% of genomes in levels containing both classes, single-lab subset):
phylogroup 100%, ST 83%, year 96%, country 95%, host 93% — versus **0%** of BacSPaD genomes in mixed projects.

**Cohort (final):** PRJNA592536 ∩ broiler chicken ∩ United Kingdom → `avian_manifest_uk_ready.csv`,
**271 genomes: 147 Infection / 124 Asymptomatic**. Host filter removes the sharpest confounder
(wildfowl/gull all Asymptomatic, turkey all Infection); UK filter removes Sweden/Finland (Infection-only)
and the US block missing from Figshare (missing-assembly skew p = 0.326 UK vs 0.059 all-country).
Sensitivity cohort: all countries, 321 genomes (189/132).

Not recorded in the metadata, so not held out: farm/flock. ST is the grouping variable (47 levels,
11% unknown → singletons); clonal complex is 37% null and unusable.

## Steps 02a–02c — provenance, before any model

- **Window size 10 kb.** Draft SPAdes assemblies (median 378 contigs, N50 46 kb): Experiment 1's
  100 kb windows cover 17.6% of sequence and give 93 genomes zero windows. 10 kb keeps 74% (≈383
  windows/genome); window loss is not label-correlated at any size down to 5 kb (p 0.19–0.66).
- **Technical differences survive lineage conditioning:** ambiguity (genomes with any N: 46.8%
  Asymptomatic vs 21.8% Infection; p = 0.0001 after phylogroup centring) and GC (p = 0.004). Contig
  count attenuates → mostly lineage.
- **The metadata-only floor.** Six assembly numbers (contig count, N50, total length, longest contig,
  GC%, ambiguity%), no sequence: **AUC 0.680 random folds, 0.619 leave-one-ST-out, 0.571
  leave-one-phylogroup-out**; permutation null 0.498 ± 0.045 (0/200 reached 0.680).

**Revised question:** not "does a 6-mer model beat chance" but **"does it beat assembly metadata under
the same CV, and does it add anything on top?"** — exactly the brief's Task 5. Mitigation: drop every
window containing an ambiguous base (1,439 of 103,703 windows, 1.4%).

## Model (matches Experiment 1)

Windows are training rows; StandardScaler in-pipeline; logistic regression (liblinear); equal genome
weight; genome score = mean window probability; AUC per genome. k=6 capped at 150 windows/genome.
Schemes: random 5-fold; **ST-grouped `StratifiedGroupKFold` (primary)**; leave-one-phylogroup-out
(8 uneven groups — direction only). 3 seeds.

## Step 06 — headline table (pooled genome AUC)

| Model | Features | random | **ST-grouped** | phylogroup |
|---|---|---|---|---|
| metadata | 6 | 0.680 | **0.660** | 0.571 |
| metadata_no_amb | 5 | 0.646 | 0.623 | 0.535 |
| kmer_k3 (= composition) | 32 | 0.524 | 0.467 | 0.348 |
| kmer_k4 | 136 | 0.594 | 0.478 | 0.342 |
| kmer_k6 | 2,080 | 0.679 | **0.603** | 0.442 |
| meta+kmer_k6 | 2,086 | 0.727 | **0.692** | 0.607 |

- k-mers alone **lose to metadata** under ST-grouping (0.603 vs 0.660). On random folds they look
  competitive (0.679) — the gap between random and ST-grouped is the lineage confound.
- Composition (k=3, k=4) carries nothing once lineage is held apart.

## Step 08 — paired per-fold test (authoritative)

15 folds (5 × 3 seeds); both models score the same held-out genomes; difference taken per fold.

| C | scheme | metadata | kmer_k6 | meta+kmer | Δ | folds + | Wilcoxon p | kmer − meta |
|---|---|---|---|---|---|---|---|---|
| 0.01 | **ST** | 0.637 | 0.618 | 0.665 | **+0.027** | 12/15 | **0.015** | −0.020 |
| 0.10 | **ST** | 0.665 | 0.629 | 0.693 | **+0.029** | 11/15 | **0.048** | −0.036 |
| 1.00 | **ST** | 0.662 | 0.626 | 0.693 | **+0.031** | 10/15 | **0.039** | −0.036 |
| 1.00 | random | 0.681 | 0.691 | 0.728 | +0.048 | 15/15 | 0.0001 | +0.010 |

The increment never changes sign and barely moves across a 100× range of C → not an overfitting artefact.

**Dimensionality control (k=3, k=4, same paired test, ST):** Δ = −0.003 to +0.001, Wilcoxon p 0.15–0.64.
If the +0.03 came from simply adding columns, 136 extra 4-mer columns would show some of it. They don't:
the increment is specific to 6-mers.

## Step 09 — clonality (Mash)

422 genome pairs at Mash distance < 0.001 → 145 near-identical clusters among the 271 genomes
(flock-level clonality, as expected for colibacillosis). About 55 of these close pairs straddled the
ST-grouped folds in every seed, so **ST-grouping alone was not
enough**. Re-running step 08 with **Mash clusters as the groups** — the strictest grouping available
(`analysis/experiment_5/train_mash/`):

| C | metadata | kmer_k6 | meta+kmer | Δ | folds + | Wilcoxon p |
|---|---|---|---|---|---|---|
| 0.01 | 0.655 | 0.647 | 0.688 | +0.032 | 12/15 | 0.0026 |
| 1.00 | 0.659 | 0.645 | 0.695 | +0.036 | 14/15 | 0.0003 |

The increment survives — and gets *more* consistent — when clonal isolates are kept together.
k-mers alone still sit below metadata (−0.009 / −0.014).

## Step 10 — are the useful 6-mers the same each time?

- Full 2,080-coefficient vectors between folds: Spearman ρ 0.70–0.85 (mean 0.78).
- Top-50 words by |coefficient|: Jaccard 0.14–0.33 (mean 0.24) vs ~0.012 for random sets — similar
  to Experiment 4's 0.28–0.29 on BacSPaD.
- **7 words recur in all 5 folds** (e.g. GAGACC, CAACCC → Infection; GCCGGC, GGGTTA → Asymptomatic),
  only one palindrome, no obvious known element. A small, partly stable set — not a clean motif.

## Sensitivity — all countries (321 genomes, `train_all/`)

ST-grouped: metadata 0.651, kmer_k6 0.598, meta+kmer_k6 0.697. Same pattern as the UK cohort.

## Two methodological errors (kept on record)

1. **Step 07's dimensionality null had no power.** Shuffling 2,080 k-mer columns across genomes is
   catastrophic (mean Δ −0.136), so almost any real feature set "beats" it — it certified a Δ of −0.042
   as "REAL". Those verdicts are void. Label permutation (NULL B, ~0.49) behaved correctly.
2. **Step 07's genome-level model, not step 06, was the outlier.** 271 rows × 2,086 features is where
   logistic regression goes unstable. Step 08 (window-level, paired, C-swept) reproduces step 06.
   Step 07's single-feature-set numbers remain usable (genome-level k=6: 0.725 random → 0.610 ST —
   the cleanest single measure of the lineage confound).

## Conclusion

1. **Sequence alone loses to assembly metadata** under lineage-grouped CV (0.603 vs 0.660).
2. **Sequence adds a small, real increment on top of metadata**: +0.027 to +0.036, significant under
   ST and Mash grouping, stable across C, absent for k=3/4.

Most of what the model appears to learn is superficial; a small residue (~0.03 AUC) is not.

## Caveats for the report

- Different host and definition of pathogenic from Experiments 1–2: an independent second test, not a continuation.
- Draft contig assemblies; 10 kb windows (Experiments 1–4 used complete genomes / 100 kb).
- Farm/flock could not be held out (not in metadata); Mash grouping is the closest proxy.
- Figshare covers 90.3% of the UK cohort; the missing block is structured (US + two UK series).
- APEC emerges from the commensal gut population and no single virulence gene is present in all
  disease isolates, so a weak signal is biologically unsurprising.
- Alternative design not taken: Galardini et al. 2020 (measured mouse virulence, but multi-lab).

## Run order

```bash
bash scripts/experiment_5/01c_fetch_assemblies.sh                 # Figshare download + extract
python scripts/experiment_5/01a_inspect_avian_metadata.py
python scripts/experiment_5/01b_crosstab_avian.py                  # decision gate
python scripts/experiment_5/01d_build_manifest.py                  # do NOT re-run: manifests are committed
python scripts/experiment_5/02a_contig_diagnostics.py
python scripts/experiment_5/02b_provenance_stratify.py
python scripts/experiment_5/02c_metadata_baseline.py
python scripts/experiment_5/make_avian_extractor.py --check        # 03_* is generated from Exp 1's extractor
for k in 3 4 6; do
  python scripts/experiment_5/03_extract_kmer_features_avian.py --k $k --window-size 10000 \
      --manifest data/metadata/avian/avian_manifest_uk_ready.csv \
      --output-dir data/processed/experiment_5/uk --fasta-column fasta_path \
      --labels "Infection,Asymptomatic" --positive-label Infection --max-ambiguous-bases 0
done
python scripts/experiment_5/06_train_avian.py --k 3 4 6 --out analysis/experiment_5/train   # ~30 min for k=6
python scripts/experiment_5/08_paired_test.py --k 6 --C 0.01 0.1 1.0                         # ~35 min
python scripts/experiment_5/09_mash_clonality.py                                              # needs mash
python scripts/experiment_5/08_paired_test.py --k 6 --C 0.01 1.0 \
    --group-table analysis/experiment_5/mash/mash_clusters.csv --out analysis/experiment_5/train_mash
python scripts/experiment_5/10_feature_stability.py
```
