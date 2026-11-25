# Tool: Claude | Model: Claude Opus 5.5 | Date: 2026-11-22

# Interpretation of the eleven observations

**Overall summary.** Three factors explain most of the results:

- **The HP/NHP labels are confounded with submitting project and lineage.** The pathogenicity classifier mostly learned who submitted the genome, not pathogenicity.
- **Most of the "real vs shuffled" signal is reading-frame (codon) periodicity in protein-coding DNA.** Order-free word counts cannot see it.
- **The non-coding signal comes from multi-copy structured RNA and repeat elements.** These include tRNAs and probably REP sequences.

Several AUC differences also rest on small samples (100 genomes, 20 test genomes), so I flag uncertainty where it matters.

---

## Observation 1: HP vs NHP classification

**Explanation.** The label is almost perfectly confounded with BioProject, and BioProjects are partly confounded with lineage. Projects are label-pure, and 6-mers identify the project with AUC 0.86–0.98, so a "project fingerprint" works as a label predictor. The fingerprint could come from several sources:
- sampling of clonal or outbreak lineages,
- sequencing platform and basecaller,
- assembler and polishing,
- whether plasmids were included,
- contamination.

Holding out projects alone (0.72) or lineage alone (0.72) leaves a route through the other. For example, related projects sample related lineages. Removing both drops performance to chance (0.49). The random-removal control (0.61–0.65) shows that lost training data explains only part of that drop.

**Confidence: high** that the reported 0.79 is mostly not a pathogenicity signal. **Medium** on which component dominates (project artefact vs lineage). With about 100 genomes, an AUC confidence interval is roughly ±0.1, so 0.49 vs 0.63 is suggestive rather than decisive.

**Alternative.** Pathogenicity is genuinely lineage-associated, through pathogenicity islands, prophages and plasmids. Removing related projects simply removes the only training examples of the relevant lineages.

**Tests.**
1. Build models from technical covariates only and see how well they predict the label. Candidate covariates: contig count, N50, genome size, GC, plasmid contig fraction, and platform/assembler from metadata.
2. Recompute 6-mer frequencies on core-genome regions only (shared genes from a Panaroo/Roary alignment), then on accessory regions only.
   - If the label signal sits in the accessory or plasmid fraction, or disappears after uniform reassembly from raw reads, it was artefact or mobile content.
   - If it survives in the core genome under lineage hold-out, it is a lineage signal.
3. Run phylogeny-aware gene-presence GWAS for known virulence genes (pyseer with a kinship matrix). This gives an interpretable baseline.
4. Repeat every split 50 or more times to get AUC distributions.

## Observation 2: Real vs shuffled DNA

**Explanation.**
- **6-mer logistic regression.** Once 5-mer counts are fixed, the only information left in 6-mer counts is a tiny higher-order residue. That residue is also very sparse in 200 bp (about 195 6-mers spread over 2,080 features), so AUC collapses toward chance.
- **CNN.** The CNN barely degrades because it uses positional structure that no word-count-preserving shuffle keeps. The main such structure is the 3-base periodicity of coding sequence. Obs 3 and 4 confirm this.
- **Why shuffles break phase.** In a 200 bp window, a 5-let shuffle has few valid Eulerian paths. The shuffle therefore mostly swaps large blocks, and each junction breaks the codon phase. A phase-aware model detects those breaks.

**Confidence: high,** given Obs 3, 4 and 10.

**Alternatives.**
- The CNN detects longer motifs such as repeats, terminators or RNA genes rather than periodicity.
- Shuffle artefacts contribute. For example, some windows have only one Eulerian path, so the "shuffle" equals the original, which caps AUC. Some algorithms also fix the first and last letters.

**Tests.**
1. Report the fraction of shuffled windows identical to their originals.
2. Generate synthetic sequences from a phase-specific (3-periodic) 5th-order Markov model trained on genes, which contains periodicity but no motifs. Shuffle them and apply the CNN.
   - High AUC means periodicity alone is sufficient.
   - Also apply the CNN to real windows reshuffled by codon-preserving vs codon-breaking procedures.
3. Shuffle-of-shuffle vs shuffle should give an AUC of 0.5. Anything higher indicates a shuffle artefact.

## Observation 3: Features that close the gap

**Explanation.** Counting 1–4-mers separately at each codon phase captures codon-position composition. Examples:
- GC3 vs GC1/GC2,
- purine bias at position 1 (the RNY pattern),
- amino-acid-specific position-2 constraints.

Sorting the three phase counts makes the features invariant to the unknown frame. That alone gets 0.882. Long strand-specific words (8-mers) do not help: 65,536 features over about 193 counts per window is hopelessly sparse, and they carry no phase information. The remaining gap to the CNN (0.882 → 0.913) probably comes from two sources:
- longer phase-specific context (codon pairs, dipeptide patterns),
- strand and orientation information, which sorting discards.

**Confidence: high** for periodicity as the main signal. **Low–medium** for what fills the residual gap.

**Alternative.** The residual comes from non-coding motifs (tRNAs, REPs, terminators; see Obs 4–5) rather than richer coding structure.

**Tests.**
1. Use mod-2, mod-4, mod-10 and mod-11 phase features as controls. Only mod-3 should help strongly.
2. Combine mod-3 features with strand-specific 8-mers, or add unsorted, orientation-labelled mod-3 features, and see whether the model reaches the CNN.
3. Evaluate the residual gap separately on coding and intergenic windows. If it lives in intergenic windows, motifs explain it. If it lives in coding windows, richer codon context explains it.

## Observation 4: Inside vs between genes

**Explanation.**
- **Inside genes,** periodicity dominates: mod-3 features reach 0.965 and match the CNN at 200 bp.
- **Between genes,** mod-3 features sit near chance, so the signal is non-periodic. Strand-specific 8-mers do better and the CNN still reaches 0.81–0.905, which points to specific long motifs and structures:
  - tRNA and rRNA genes (Obs 5),
  - REP/BIME repeats,
  - Rho-independent terminators, whose hairpin stems are inverted repeats that k-let shuffles destroy,
  - promoters and Shine–Dalgarno sites.
- **Sampling bias.** Intergenic stretches long enough to hold 200 bp are rare in a compact genome. They are enriched for exactly these elements, plus prophage remnants and pseudogenes.

**Confidence: medium.**

**Alternatives.**
- Unannotated coding sequence leaks into "between" windows. Mod-3 near chance argues against this.
- The CNN mainly detects secondary structure (hairpin stability) rather than motif identity.

**Tests.**
1. Annotate and mask tRNAs (tRNAscan-SE), rRNA and other RNA families (Infernal cmsearch against Rfam, including REP families), and terminators (TransTermHP), then retrain.
2. Separately, use RNAfold minimum free energy of each window as a single feature. A real-vs-shuffle AUC near the CNN's would favour structure over motif identity.
3. Note that merged 6-mers vs strand-specific 8-mers changes two variables at once. Add merged 8-mers and strand-specific 6-mers to disentangle length from strand.

## Observation 5: Over-represented intergenic 8-mers

**Explanation.** Most of these words are fragments of conserved tRNA motifs:
- CTGAGCTA, TCTACCAA and GCTCTACC are reverse complements of pieces of the tRNA D-arm consensus …T**AGCTCAG**T**TGGTAGAGC**….
- ATTCGAAC, AGGTTCGA and GGATTCGA match the T-arm/TΨC-loop consensus **GGTTCGAATCC**.

Protein gene finders do not call tRNAs, so these land "between genes". Dozens of copies per genome produce the counts you see.

GATGCGGC, CCGCATCC and ATGCGGCG look like the GC-rich core of *E. coli* REP/BIME palindromes, which occur in hundreds of copies. I am not sure about the remainder (CCGACCTA, GCGCTAGC, ACTCGGAC); rRNA or other repeats are plausible.

Inside genes, the enrichment is weaker and spread over many words. That fits diffuse codon and amino-acid constraints rather than a few multi-copy elements.

**Confidence: high** for the tRNA assignment. **Medium** for REP. **Low** for the remaining words.

**Alternatives.**
- IS elements or other mobile repeats.
- rRNA operons.
- Genuine regulatory motifs, such as transcription-factor sites.

**Test.** Map every occurrence of each word, then intersect the occurrences with tRNAscan-SE, barrnap, Rfam/REP and ISfinder annotations. Then mask those elements and recompute enrichment. If enrichment largely vanishes, the words are explained by those elements.

## Observation 6: Codon embeddings

**Explanation, codon corpus.** Most of the effect survives shuffling within genes (0.62) but not across genes (0.46). So synonymous codons look alike mainly because they share gene-level contexts: genes rich in an amino acid contain all its codons. Codon-usage classes such as highly expressed vs horizontally acquired genes add to this. Order adds a further part (0.62 → 0.72, nearest-neighbour 0.20 → 0.44), consistent with local amino-acid patterns (secondary structure, hydrophobic stretches) and codon-pair effects.

**Explanation, genome-text corpus.** Its higher score (0.79) is very likely a lexical-overlap artefact, not learned semantics. With 3-mers at every offset, a word XYZ has neighbours ·XY and YZ·. Synonymous codons mostly share their first two letters, so they get near-identical left contexts automatically.

**Confidence: medium–high** for the genome-text artefact. **Medium** for the codon-text interpretation.

**Alternative.** In both corpora, similarity tracks shared prefixes and physicochemical similarity rather than synonymy as such. The genetic code places similar amino acids at shared prefixes.

**Test.** Score pairs that share a prefix but code different amino acids against synonymous pairs that do not share a prefix.
- Prefix-sharing, non-synonymous examples: ATA/ATG, TGG/TGA, GAT/GAA, AGA/AGC.
- Synonymous, non-prefix-sharing examples: TTA vs CTG for Leu, AGC vs TCC for Ser, AGA vs CGT for Arg.

If prefix pairs score as high as synonymous pairs in genome text, the overlap explanation holds. If synonymous non-prefix pairs still cluster in codon text, there is genuine synonymy learning. A second check: build a synthetic corpus by back-translating the real proteins with codons chosen at random from each amino acid's codon set. The embedding should still recover synonymy if amino-acid context is the driver.

## Observation 7: Next-letter entropy

**Explanation.** Local context buys little: about 0.07 bits per base by order 7. Bacterial DNA is close to incompressible at short range. This is expected for densely coding genomes with composition near 50% GC. Two caveats apply:
- A homogeneous Markov model averages over the three codon phases and both strands, so it misses most of the periodic structure.
- Plug-in estimates at high order are biased downward. At order 7 there are about 49k free parameters on about 10⁷ bases, a bias of roughly 0.003–0.005 bits. That is comparable to the per-order steps you observe.

**Confidence: high** that the information gain is small. **Medium** on how much of the tail is real.

**Alternative.** Each additional letter genuinely adds context, for example from repeats and long motifs.

**Tests.**
1. Estimate cross-entropy on held-out halves of each genome, or on held-out genomes, rather than in-sample. Real gains survive; bias does not.
2. Fit a 3-periodic, phase-aware Markov model to genes (GeneMark-style). It should lower entropy noticeably more than the homogeneous model.

## Observation 8: Under- and over-represented 4-mers

**Explanation.**
- **CTAG at 0.29** is the classic, very strong depletion seen in *E. coli* and other γ-proteobacteria. Likely contributors:
  - CTAG contains the rare TAG (amber) stop and the rare CTA leucine codon,
  - Vsr very-short-patch repair at CTAG-related contexts,
  - avoidance of palindromic restriction sites.
- **GGCC and TATA** are also palindromes, which supports a restriction-avoidance component.
- **The rest of both lists** probably reflects codon usage and amino-acid composition that a homogeneous 3rd-order model cannot absorb. For instance, CCAG/CTGG relates to CTG, the most common leucine codon.
- **CCAG and CACC** are also both contained in the reverse complement of the *E. coli* Chi site (GCTGGTGG), which is famously over-represented.

**Confidence: high** for CTAG depletion being real and well known. **Medium** for the attribution to its causes.

**Alternative.** Everything is a codon effect, with no frame-independent selection against CTAG.

**Test.** Compute observed/expected separately for:
- intergenic DNA,
- each codon-phase register of CTAG inside genes,
- genes after synonymous codon shuffling that preserves protein and codon usage.

Depletion in intergenic DNA and in registers that create neither TAG nor CTA indicates frame-independent selection. Comparing species that lack Vsr or carry different restriction systems adds evidence.

## Observation 9: Transformers vs CNN

**Explanation.** The nucleotide transformer scores 0.50 on every task, even though trivial features reach 0.935. That points to a broken model, not absent signal. The most parsimonious cause is missing or ineffective positional information combined with pooling, which makes the model permutation-invariant:
- **Nucleotide tokens:** the model sees only base composition, which every shuffle preserves exactly, so AUC is exactly 0.5.
- **6-mer tokens:** the model sees a bag of 6-mers, so it matches 6-mer logistic regression almost exactly. It does: 0.603/0.836/0.940 vs 0.608/0.826/0.935.

**Confidence: medium–high.** The numerical match is striking.

**Alternative.** Optimisation failure for the nucleotide model (collapse, learning rate, too little data), and underfitting for the k-mer model.

**Tests.**
1. Permute token order within test windows and compare predictions. Unchanged predictions confirm permutation invariance.
2. Check the training AUC. A collapsed nucleotide model will be about 0.5 even on training data.
3. Add sinusoidal or rotary positional encodings, or a convolutional stem, and retrain.

## Observation 10: Transfer to other species

**Explanation.** The CNN transfers almost undiminished because codon periodicity is universal. It transfers best in high-GC genomes (*Pseudomonas* 0.971, *Mycobacterium* 0.94), where third positions are strongly GC-biased and the 3-periodicity is very strong. It transfers worst in low-GC Firmicutes (*Staphylococcus* 0.73, *Bacillus* 0.82), where the phase contrast is weaker.

Word-count models are not like that. They learn species-specific oligonucleotide residues (the "genomic signature"), so they decay with phylogenetic distance: *Salmonella* > *Klebsiella* > distant taxa on the tetra task.

**Confidence: high.**

**Alternative.** The CNN learns a GC-dependent artefact of the shuffling procedure rather than biology.

**Test.** For each genome, measure periodicity strength (GC3 − GC1, or Fourier power at period 3 in genes) and correlate it with CNN AUC. Then evaluate on coding-only vs intergenic-only windows per species. If periodicity is the cause, coding windows carry the transfer and AUC tracks periodicity strength. Running the CNN on GC-matched synthetic Markov sequences and their shuffles should give an AUC of about 0.5.

## Observation 11: Words used by the HP/NHP classifier

**Explanation.** The frequency differences are about 1% and highly project-structured (within-class R² 0.3–0.7). These are batch or lineage markers, not virulence words. Some details fit sequencing artefacts specifically:
- CCAGGA and CCCCAG overlap the Dcm methylation motif CCWGG. Older Nanopore basecallers make systematic errors at that motif.
- AGGAAG/GGAAGA are purine-rich and homopolymer-adjacent.
- The CTAG-containing words are very rare, so a few kb of plasmid, contaminant or mis-assembly shifts them.

**Confidence: medium–high** that they are batch or lineage markers. **Low** for the platform-specific details.

**Alternative.** Genuine lineage-specific compositional differences, perhaps carried by accessory or virulence-associated DNA.

**Test.**
1. Regress each word's frequency on platform, assembler, contig count and plasmid content, then compare core-genome vs accessory frequencies.
2. Reassemble a subset from raw reads with one pipeline. If the words' discriminative power vanishes after uniform reassembly, they were artefacts.
3. Compare counts at Dcm motifs between Nanopore-only and Illumina assemblies of the same strains.

---

## What did the models learn about DNA as a language?

The models learned DNA's main grammatical rule: protein-coding DNA is written in three-letter words with a consistent reading frame and phase-specific letter preferences. Only position-aware models (CNNs and frame-aware features) could see it, and it holds across bacteria. Their vocabulary was a short list of strongly constrained words: avoided ones like CTAG and palindromes, and stock phrases from multi-copy RNA and repeat elements such as tRNA arms and REPs. They learned some context: synonymous codons share neighbourhoods. That comes mostly from gene-level amino-acid composition, and in overlapping-k-mer text partly from shared spelling. They did not learn meaning: the pathogenicity "semantics" was really submitter and lineage identity, the text is nearly unpredictable letter by letter (about 0.07 bits gained), and nothing tested here touched function, regulation or phenotype.