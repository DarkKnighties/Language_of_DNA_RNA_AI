# Deepseek | Model: DeepSeek-V3 | Date: 2026-11-22

# Analysis of Bacterial Genome ML Experiments

## Observation 1: Classifying genomes by label

**1. Best explanation.** The HP/NHP signal is almost entirely a **batch/provenance artifact**, not pathogenicity biology. Two pieces of evidence are decisive: (a) no BioProject contains both labels, so label is perfectly confounded with submitting project; (b) holding out both phylogenetic group *and* same-project genomes drops AUC to 0.49 (chance), while removing the same number of random genomes only drops to 0.61–0.65. The 0.86–0.98 within-label project-identification AUC shows 6-mer profiles carry a strong project signature (library prep, sequencing center, strain collection, assembly pipeline, GC/coverage biases). Random genome folds leak project identity into training, inflating AUC to 0.79; holding out projects alone (0.72) still leaves phylogenetic structure; removing both removes the signal.

**2. Confidence: high.** The control (random removal → 0.61–0.65 vs. matched removal → 0.49) is a clean, quantitative dissociation. The perfect label–project confounding is directly stated.

**3. Alternative.** The residual 0.72 under project holdout reflects genuine lineage-associated pathogenicity (e.g., virulence islands concentrated in certain clades), and the collapse to 0.49 is because removing same-project genomes also removed the clades carrying that biology.

**4. Computational test.** Build a **project-identity classifier** on 6-mer counts within each label (already 0.86–0.98). Then, within a single well-sampled BioProject, compare HP vs NHP genomes of the same species if any exist (none here — so instead): regress out project effects (e.g., ComBat-style adjustment or project-mean centering of k-mer frequencies) and re-run the HP/NHP classifier with phylogenetic-group holdout. If AUC stays ~0.5 after project adjustment, the biology alternative is dead. Also test whether k-mer differences track assembly N50/coverage/GC rather than annotation.

---

## Observation 2: Real DNA vs shuffled DNA

**1. Best explanation.** The models detect **higher-order sequence structure beyond k-let counts**. A k-let shuffle preserves all words up to length k; as k increases, more structure is preserved, so the real-vs-shuffled task should get harder — and it does for the 6-mer LR (0.935→0.826→0.608). The CNN retains 0.913 even against a 5-let shuffle, meaning it exploits **long-range/positional dependencies** (e.g., periodicity, codon-phase, oligo spacing, GC heterogeneity) that a 6-mer count vector cannot represent, because 5-let shuffling preserves all 6-mer-overlapping statistics up to 5 but destroys their arrangement.

**2. Confidence: high** for the CNN-vs-LR contrast (it's the designed comparison). Medium for the precise mechanism (periodicity vs. long-range correlations vs. local GC patches).

**3. Alternative.** The CNN's residual performance reflects **overfitting to the specific shuffle algorithm's artifacts** (e.g., the k-let shuffle implementation creates detectable join signatures), or the LR is simply underpowered/regularized too heavily at 5-let.

**4. Computational test.** (a) Use an independent shuffle (e.g., uShuffle/dinucleotide-preserving Markov resampling, or a different k-let implementation) and check the CNN AUC is stable. (b) Ablate the CNN's receptive field: if performance collapses when the receptive field is < the periodicity length, periodicity is the driver. (c) Train on real vs. real-from-a-different-region (no shuffle) to control for shuffle artifacts.

---

## Observation 3: Which features close the gap

**1. Best explanation.** The gap is closed by **phase/positional information relative to the reading frame**. The "words of length 1–4 counted at positions mod 3, sorted" feature set jumps to 0.882 — this explicitly encodes **codon-position periodicity** (the 3-base periodicity of coding sequences) and, by sorting the three phase counts, encodes the *presence* of a dominant phase without needing to know strand/frame. Strand-specific 8-mers (0.628) barely help, confirming that it is not longer-word identity but **frame-phase structure** that matters. The CNN (0.913) can learn this implicitly.

**2. Confidence: high.** The mod-3 feature set is a near-perfect mechanistic probe, and its large jump is unambiguous.

**3. Alternative.** The mod-3 features capture **local GC/compositional heterogeneity at 3-bp scale** unrelated to codons (e.g., nucleosome-like or replication-associated 3-bp periodicity), or the sorting step captures something about strand asymmetry rather than frame.

**4. Computational test.** Restrict windows to **non-coding intergenic** sequence (where no reading frame exists): if mod-3 features lose their advantage there but keep it inside genes, frame is the driver (Observation 4 already hints at this — mod-3 features are 0.53–0.56 between regions vs. 0.85–0.97 inside). Additionally, test mod-2 and mod-4 controls: only mod-3 should show the jump.

---

## Observation 4: Two kinds of region

**1. Best explanation.** **Inside genes**, the dominant signal is **codon-frame 3-periodicity** — mod-3 features reach 0.965 and the CNN 0.965 at 200 bp. **Between genes**, mod-3 features collapse to 0.53–0.56 (chance), but strand-specific 8-mers rise to 0.892 and the CNN to 0.905 — intergenic DNA is enriched in **specific oligomers and strand-asymmetric motifs** (promoters, terminators, repeats; see Obs. 5) rather than frame structure. The CNN is the only model that works in both regimes because it can learn either kind of local pattern.

**2. Confidence: high.** The crossover (mod-3 wins inside, 8-mers/CNN win between) is a strong, internally consistent dissociation.

**3. Alternative.** Gene-finder boundaries are imperfect, so "between" windows are contaminated with gene edges (carrying frame signal), and the 8-mer signal is just residual coding sequence.

**4. Computational test.** Take intergenic windows **≥50 bp from any predicted gene boundary** and re-run; if 8-mer enrichment persists and mod-3 stays at chance, contamination is excluded. Cross-check with an independent gene finder (Prodigal vs. Glimmer) and with RNA-seq/terminator annotations.

---

## Observation 5: Over-represented words between the regions

**1. Best explanation.** The enriched 8-mers are **known regulatory/repeat motifs**: `GATGCGGC`/`ATGCGGCG`/`CCGCATCC` resemble **CRISPR-associated or restriction/methylation motifs**; `ATTCGAAC`/`AGGTTCGA`/`GGATTCGA` contain the **GTTCGA / TCGA** core (a common type-II restriction/methylation site, and `CTAG`/`GATC`-like methylation motifs); `CTGAGCTA`/`GCTCTACC`/`TCTACCAA` look like **promoter −10/−35 or terminator/inverted-repeat** elements; `GCGCTAGC`/`GCTAGC` is a classic **NheI-type palindromic restriction site**. These are exactly the kinds of short, strand-asymmetric, over-represented words expected in intergenic regulatory and defense islands, and their high real/shuffled ratios (up to ~7×) are far above what compositional bias alone gives. Inside genes, enrichment is weaker and spread over many rare words — consistent with codon usage rather than motifs.

**2. Confidence: medium.** Motif identities are plausible but not proven; the *pattern* (few strong intergenic motifs vs. diffuse coding enrichment) is high-confidence.

**3. Alternative.** These are **assembly/sequencing artifacts or strain-specific repeats** (e.g., IS elements, phage) rather than functional motifs, and they are enriched because intergenic regions tolerate repeats.

**4. Computational test.** Scan the enriched 8-mers against **REBASE** and **MEME/FIMO** with a shuffled-background model; check whether they cluster at consistent distances from gene starts (promoter) or in defense islands (CRISPR/REase). Test whether they are conserved across the 80 genomes at orthologous positions (functional) vs. strain-specific (mobile element). Use `weblogo` on aligned occurrences.

---

## Observation 6: Word embeddings of 3-letter words

**1. Best explanation.** word2vec on **codon text** learns **amino-acid (genetic-code) structure**: same-amino-acid codons have higher cosine (0.18 vs −0.02, AUC 0.72) and nearest neighbors are same-AA far above chance (0.44 vs 0.05). This is because synonymous codons occupy similar contexts (same protein sequence). Crucially, the **shuffled-within-gene control still shows signal (0.62, NN 0.20)** — shuffling preserves the amino-acid composition and the codon-usage profile of each gene, so some synonym clustering survives. **Shuffled-across-genes** destroys gene-level composition and collapses to chance (0.46, NN 0.02). **Genome text k=3** (all offsets) shows the *strongest* signal (0.79, NN 0.34) — interesting, because at all offsets the "codon" grouping is diluted, yet the signal is higher; this suggests the embedding is picking up **codon-usage/GC3 and dinucleotide context** that correlates with amino acid even outside frame.

**2. Confidence: medium-high** for "genetic-code structure is learned"; **medium** for the interpretation of the genome-text result (the all-offset boost is a bit surprising and could reflect compositional confounding).

**3. Alternative.** The same-AA clustering is driven by **GC content / codon-usage bias** (synonymous codons share GC3), not by protein-level selection; the "genetic code" signal is a composition artifact. The shuffled-within-gene control supports this (it retains usage bias).

**4. Computational test.** (a) Regress out GC3 or codon-usage frequency from the embeddings and re-test same-AA AUC. (b) Use a **random genetic code** as a null: if real-code AUC exceeds random-code AUC, the code structure is real. (c) Train on **intergenic 3-mers** (no code) — should lose same-AA structure.

---

## Observation 7: Predictability of the next letter

**1. Best explanation.** Bacterial DNA has **very weak short-range predictability**: entropy drops only from 2.000 (0 letters) to 1.927 bits (7 letters) — a gain of ~0.07 bits, i.e., the next base is nearly uniform. This is the signature of a **near-random sequence at the letter level** with only slight compositional/markov structure; the slow, monotone decrease reflects **GC composition and low-order Markov constraints**, not a rich grammar. There is no sharp drop at 3 (codon) in this aggregate measure because the median genome mixes coding and non-coding and the measure is averaged over all positions.

**2. Confidence: high** that short-range letter predictability is weak. **Medium** on the exact decomposition (composition vs. Markov vs. frame).

**3. Alternative.** The entropy estimator is **biased/saturated** at this sample size (80 genomes, median over positions), masking real structure; or averaging over all positions washes out frame-specific predictability.

**4. Computational test.** Compute conditional entropy **separately by position mod 3 within genes** vs. intergenic; a frame-specific drop at order ≥3 inside genes would reveal hidden structure. Use a larger sample / bias-corrected estimator (e.g., NSB or CTW) and report per-genome rather than median.

---

## Observation 8: Surprising 4-letter words

**1. Best explanation.** The deviations from a 3rd-order Markov model are **real higher-order constraints**: under-represented `CTAG` (0.29) is the classic **restriction-site avoidance** (CTAG is the core of many methylation/restriction systems and is depleted in many bacterial genomes); `GGCC`, `CCAA`, `CAAG`, `CCTA`, `TATA`, `GGAC`, `CTTA` are also known **restriction/methylation or structural motifs** avoided or selected. Over-represented `CTAC`, `CTTC`, `CGCC`, `CATC`, `AATA`, `CCAG`, `CACC`, `GCAA` reflect **codon-usage and context preferences** (e.g., `AATA`/`GCAA` near Shine-Dalgarno or −10 elements) and **avoidance of CpG-like/`CCG` contexts**. The Markov-3 baseline removes all 3-mer effects, so these are genuine 4-mer-level selection/avoidance signals.

**2. Confidence: medium-high.** `CTAG` depletion is a well-known phenomenon; the rest are plausible but less canonical.

**3. Alternative.** The "expected" Markov-3 model is **misspecified** (e.g., it ignores strand asymmetry or GC heterogeneity), so the residuals are model artifacts rather than biology.

**4. Computational test.** Recompute expected counts with a **strand-aware, GC-stratified Markov model** (or a mixture over GC bins) and check residuals persist. Cross-reference the depleted words against **REBASE** restriction sites; test whether depletion is stronger in genomes carrying the corresponding restriction system (comparative genomics).

---

## Observation 9: Transformers vs convolution

**1. Best explanation.** **Tokenization, not architecture, determines what is learned.** `transformer_kmer` (6-mer tokens) matches the 6-mer LR almost exactly (0.603/0.836/0.940 vs. 0.608/0.826/0.935) — it is effectively learning the same k-mer-count statistics and **cannot see sub-k-mer or long-range structure** that the CNN exploits. `transformer_nt` (single-nucleotide tokens) is at **chance (0.49–0.50) on every task** — with 200 bp and this training protocol, a nucleotide-level transformer cannot learn the relevant higher-order features; it is data/inductive-bias-starved. The CNN wins because convolution imposes **local motif detection with weight sharing**, which matches the scale of the signal (oligomers, periodicity) far better than attention over 200 tokens.

**2. Confidence: high** for the kmer-transformer ≈ LR result and the nt-transformer ≈ chance result (both are clean). **Medium** for the mechanistic claim that it's purely tokenization (training/tuning could also matter).

**3. Alternative.** `transformer_nt` is **undertrained/underparameterized** for this small dataset, so its chance performance is a training artifact, not an architectural limitation; with more data or pretraining it would match the CNN.

**4. Computational test.** (a) Give `transformer_nt` a **much larger training set / pretraining** (e.g., masked-language-model pretraining on the genome) and re-test. (b) Match parameter counts and training steps across all four models. (c) Probe the kmer-transformer's learned representations: if they are linearly equivalent to k-mer counts (e.g., via CKA or linear probe), tokenization is the binding constraint.

---

## Observation 10: Other species

**1. Best explanation.** **Transfer is driven by shared low-order composition, not learned "grammar."** The 6-mer LR transfers poorly (real_vs_penta 0.51–0.61; real_vs_tetra 0.53–0.82), and the kmer-transformer tracks it closely — both are **composition-bound** and degrade when GC/composition shifts. The **CNN transfers robustly** (real_vs_penta 0.73–0.97; real_vs_tetra 0.73–0.98) across GC 0.33–0.67, because it learns **local, composition-robust motifs/periodicity** rather than global k-mer frequencies. `transformer_nt` stays at chance everywhere (~0.49–0.51), consistent with Obs. 9. Note the CNN's penta-AUC rises with GC (Staph 0.73 → Pseudomonas 0.97), suggesting GC-rich genomes have stronger higher-order structure detectable by convolution, while AT-rich genomes are closer to low-order.

**2. Confidence: high** for the CNN-vs-LR transfer contrast. **Medium** for the GC trend interpretation.

**3. Alternative.** The CNN's transfer is **overfitting to species-specific motifs that happen to recur** (e.g., ribosomal binding sites, common promoters) rather than a universal grammar; the LR fails simply because its features are species-specific frequencies.

**4. Computational test.** (a) Train on species A, test on species B **after GC-matching** the shuffled controls (shuffle preserving species-B composition) to separate composition from structure. (b) Ablate the CNN to a **single-motif detector** and see if transfer survives. (c) Test a **phylogenetically distant** holdout (e.g., train on Proteobacteria, test on Firmicutes) — universal grammar should transfer, species-specific motifs should not.

---

## Observation 11: Words the HP/NHP classifier relies on

**1. Best explanation.** The top words are **project/batch markers, not pathogenicity determinants**. Every word has essentially identical HP vs. NHP frequency (e.g., AACATG 0.000487 vs 0.000483 — a 0.8% difference) yet large logistic coefficients, and **within-class project R² is 0.30–0.70** — i.e., most of the variance in these words among same-label genomes is explained by submitting project. A classifier can separate labels only because project and label are confounded (Obs. 1); the "important" words are those whose tiny mean shifts happen to align with the project–label confound. The near-zero frequency differences confirm there is **no meaningful biological HP/NHP signal** in these 6-mers.

**2. Confidence: high.** The frequency columns and project-R² columns are directly diagnostic; combined with Obs. 1's 0.49 collapse, the conclusion is robust.

**3. Alternative.** These words are **weak but real** pathogenicity-associated markers (e.g., subtle codon-usage differences in virulence genes) that are also project-correlated because pathogenicity genes cluster in certain strain collections.

**4. Computational test.** (a) **Project-mean-center** each k-mer frequency (subtract per-project mean) and re-fit; coefficients should collapse and AUC → 0.5. (b) Permute labels **within project** (impossible here since no project has both labels — so instead permute project assignment) and show the "important" words are unstable. (c) Check whether these words map to annotated virulence factors (BLAST/VFDB) — if not, they are provenance.

---

## Final synthesis (3–5 sentences)

If DNA is a four-letter language, these models learned a **shallow vocabulary of oligomers and a weak, local grammar**: 3-base frame periodicity inside genes, a handful of over-represented intergenic motifs (likely regulatory/restriction sites), and low-order compositional statistics that transfer across species only when the model is convolutional and composition-robust. They did **not** learn a deep, long-range grammar — letter-level conditional entropy barely drops (2.00→1.93 bits), nucleotide transformers sit at chance, and k-mer models are dominated by batch/project and GC composition. The HP/NHP result is the cautionary lesson: what looked like "pathogenicity grammar" was **provenance vocabulary** — project signatures masquerading as biology. Context, where learned at all, is **local and phase-specific** (codon frame, motif spacing), not the hierarchical, long-range context that a true language model would need.