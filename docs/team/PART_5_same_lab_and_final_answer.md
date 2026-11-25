# Part 5 — Removing the lab by design, and the final answer

**Owner:** _Person 5_ · **Experiment:** 5, plus the Task 7 synthesis · **Brief tasks:** 5 (meaningful pattern or superficial characteristic?), 7 (can the model "read" DNA?), deliverable "final presentation: what the AI learned and what it did not"

**Your story in one line:** We found a cohort where one lab sequenced both sick and healthy chickens' *E. coli*; even there, six assembly-quality numbers (no DNA at all) beat 2,080 6-mer features, but 6-mers do add a small, reproducible +0.03 AUC on top — so the final answer is "real grammar, not disease grammar".

---

## What you own (your zip)

| Path | What it is |
|---|---|
| `scripts/experiment_5/01a–01d` | Inspect avian metadata, crosstab confounders (decision gate), fetch Figshare assemblies, build cohort manifests |
| `scripts/experiment_5/02a–02c` | Contig diagnostics + window size, provenance stratified by lineage, **metadata-only floor** |
| `scripts/experiment_5/make_avian_extractor.py` → `03_extract_kmer_features_avian.py` | Generates the avian extractor by patching Part 1's (keeps the numerics identical) |
| `scripts/experiment_5/06–10` | Train vs floor, nested null, **paired per-fold test**, Mash clonality, feature stability |
| `data/metadata/avian/` | Cohort manifests (UK 271 primary; all-country 321 sensitivity) |
| `analysis/experiment_5/**` | All outputs |
| `docs/EXPERIMENT_5.md` | Full Experiment 5 write-up |
| `docs/FINAL_ANSWER_TASK7.md` | The answer to Task 7, drawing on all five parts |
| `docs/final_results_and_writeup.md`, `docs/dna_project_summary.pdf` | Earlier consolidated write-up (Exps 1–3) and summary PDF — update them with Experiment 5 |

## What was done

1. **Find a same-lab dataset.** Mageiros et al. 2021: avian *E. coli*, one lab / platform / assembler (PRJNA592536). Label per isolate: *Infection* (from organs of a bird with systemic disease) vs *Asymptomatic* (faeces of a healthy bird).
2. **Check confounders before modelling.** Here 83–100% of genomes sit in phylogroups/STs/years with **both** classes — vs 0% of BacSPaD projects. Cohort fixed at UK broilers: **271 genomes, 147 / 124**.
3. **Measure the floor.** Six assembly numbers (contigs, N50, length, longest contig, GC%, N%), no sequence: **0.680 random, 0.619 leave-ST-out**. So the single lab still left a small assembly-quality difference (healthy-bird genomes are twice as likely to contain any N).
4. **Fair comparison.** 10 kb windows, N-containing windows dropped, same model as Part 1, ST-grouped CV as the primary scheme, and every k-mer model compared to metadata *under the same folds*.

## Results

| Model (ST-grouped, pooled AUC) | AUC |
|---|---|
| metadata only (6 numbers) | **0.660** |
| 3-mer (composition) | 0.467 |
| 4-mer | 0.478 |
| 6-mer (2,080 features) | **0.603** |
| metadata + 6-mer | **0.692** |

Paired per-fold test (15 folds, same genomes scored by both models):

| Grouping | Δ (meta+6-mer − meta) | Wilcoxon p |
|---|---|---|
| ST, C = 0.01 / 0.1 / 1 | +0.027 / +0.029 / +0.031 | 0.015 / 0.048 / 0.039 |
| **Mash clonal clusters** (strictest), C = 0.01 / 1 | **+0.032 / +0.036** | **0.0026 / 0.0003** |
| 3-mer or 4-mer instead of 6-mer | −0.003 to +0.001 | 0.15–0.64 (n.s.) |

- 6-mers alone **never beat metadata** under grouping.
- But they **add +0.03** on top — stable across 100× of regularisation, stronger under clonal grouping, and absent for short words (so it's not just "more columns").
- 7 six-letter words recur in all 5 folds; no clean known motif.
- All-country sensitivity cohort (321): same pattern (0.651 / 0.598 / 0.697).

## What to say (≈3–4 minutes)

1. "Part 2's problem was that every lab had only one class. The obvious objection to our negative result is: your dataset was just bad. So we found one where it can't be the lab: one lab, one machine, one assembler, sequencing *E. coli* from chickens that were sick and chickens that were healthy."
2. "Before training anything, we asked what else differs. Even in one lab, assembly quality differs a little — healthy-bird genomes are twice as likely to contain unknown bases. Six assembly numbers, no DNA at all, already give 0.66."
3. "So the real test is: does DNA beat the paperwork? Under lineage-grouped CV, 2,080 six-letter words get 0.60 — *below* the paperwork. Letter composition gets 0.47, nothing."
4. "But put the two together and the words add +0.03, every time — across regularisation, and even more consistently when we group near-identical clonal isolates. Short words add nothing, so it's not just extra columns. There's a small, real sequence signal."
5. "We also logged our mistakes: one null test was too weak and certified a *negative* effect as real. A null that's much worse than the alternative will certify almost anything."
6. **Final answer (Task 7):** "Can an AI read DNA? It learned real grammar — the codon rhythm of genes, palindromes, tRNA motifs — and that transfers across species. But the grammar of *disease* it mostly faked by reading the sequencing paperwork. With the paperwork controlled, sequence is worth about 0.03 AUC. Real, reproducible, and far too small to call reading."

## Questions you might get

- **Is avian APEC the same thing as BacSPaD's "human-pathogenic"?** No — a different host and a different, per-isolate definition. It's an independent second test, not a continuation; we say so.
- **Why not just use the 0.69 combined model as your disease detector?** Because 0.66 of it is assembly paperwork that wouldn't transfer to another lab; the sequence part is ~0.03.
- **Why 10 kb windows here vs 100 kb in Part 1?** Draft assemblies are fragmented (median 378 contigs); 100 kb windows would cover 18% of the sequence and leave 93 genomes with no windows.
- **Couldn't the +0.03 be clonal leakage?** That's why step 09 grouped by Mash clusters (145 clusters from 422 near-identical pairs). The increment got stronger, not weaker.
- **Is a weak signal surprising?** No: APEC emerges from the commensal gut population and no single virulence gene is present in every disease isolate.
- **Why couldn't you hold out farms?** The metadata doesn't record farm or flock; Mash clusters are the closest proxy.

## How to re-run

Full commands in `docs/EXPERIMENT_5.md` → "Run order". Data: `bash scripts/experiment_5/01c_fetch_assemblies.sh` (~3 GB). k=6 training ~30 min, paired test ~35 min on a laptop CPU; no GPU needed.

## Your extra job: the final presentation
Collect each part's "What to say" into the deck in order 1 → 5 and close with `docs/FINAL_ANSWER_TASK7.md`.
Update `docs/final_results_and_writeup.md` and `docs/dna_project_summary.pdf` to include Experiment 5.
