# Task 6 — AI-generated explanations vs verified results

**Set-up.** The same 11-observation prompt (`prompt.md`, built by step 09) was given to four AI tools on 2026-11-22. Each got a fresh chat, no files and no web search:

- ChatGPT (GPT-6)
- Gemini (gemini-4-hydrogen)
- Claude (Claude Opus 5.5, outside this project)
- DeepSeek (DeepSeek-V3)

The answers are saved verbatim in `answers/`. Every distinct claim was logged in `claims_log.csv` (103 claims). Each claim was judged against our results: existing Experiment 1–4 outputs, plus six new checks in `10_verify_ai_claims.py` (V1–V6) and a retrained transformer (`transformer_fixed`).

**Caveat.** The verdicts were drafted by Claude, which is also one of the four tools. Every verdict cites the number that decides it, so it can be checked independently.

## Scorecard

| Tool | Claims logged | Supported | Partly | Wrong / not supported | Untested / untestable |
|---|---|---|---|---|---|
| Claude | 30 | 17 (57%) | 6 | 5 (17%) | 2 |
| Gemini | 32 | 14 (44%) | 6 | 8 (25%) | 4 |
| DeepSeek | 23 | 11 (48%) | 4 | 8 (35%) | 0 |
| ChatGPT | 18 | 8 (44%) | 3 | 7 (39%) | 0 |

A tool that makes specific, testable claims gets more of them checked, so the claim counts differ. ChatGPT hedged most: many of its statements are lists of possibilities, and only the leading one was logged.

## What every tool got right

- **Obs 1, 11 — the disease signal is lab and lineage confounding.** This matches Experiment 2 and the noise null in step 05.
- **Obs 2–4 — the CNN's extra signal is codon periodicity inside genes and specific motifs between genes.** V3 confirms the periodicity is specific to period 3: periods 2, 4 and 5 stay at chance (0.507, 0.509, 0.511 vs 0.879).
- **Obs 7 — next-letter predictability is weak.**

## Where the tools differed, and what decided it

| Question | Verdict from our data | Who was right |
|---|---|---|
| What are the over-represented words between genes? (Obs 5) | REP palindromes + tRNA D- and T-arms (Experiment 3 motif match) | Claude, exactly. Gemini: REP + T-arm. ChatGPT: "regulatory sites" (wrong). DeepSeek: CRISPR/promoter/restriction sites (wrong). |
| Why do 3-letter words from random windows look "synonymous"? (Obs 6) | Shared spelling: unrelated codons sharing two letters score 0.37, synonyms 0.29 (V6) | Claude, Gemini. DeepSeek (codon usage/GC3) wrong; ChatGPT vague. |
| Did word2vec learn the genetic code? (Obs 6) | Only within codon boxes. Synonyms from different boxes (e.g. Leu TTA vs CTG) are not closer than random pairs (−0.021 vs −0.027) (V6) | Claude proposed this decisive test. All four over-credited "genetic-code learning" to some degree. |
| Why is CTAG avoided? (Obs 8) | Frame-independent: depleted between genes (O/E 0.49) and in the codon register that makes neither TAG nor CTA (0.28), even after removing codon usage (V4) | Gemini, Claude, DeepSeek (restriction/repair). The stop-codon-only alternative is contradicted. |
| Are the over-represented 4-mers a codon-usage effect? (Obs 8) | Mostly no: CTAC stays 1.39 between genes and under the phase-aware model (V4) | Claude's and DeepSeek's codon-usage explanation contradicted. |
| Why does the nucleotide transformer fail? (Obs 9) | It ignores position entirely. Removing positional embeddings changes nothing, and its output is constant (SD ≈ 0.0001, train AUC 0.50) (V1) | Claude (permutation invariance), Gemini (collapse). Gemini's "no warm-up" alternative is wrong: warm-up was used. |
| Would a convolutional stem fix it? (Obs 9) | No: the stem gives 0.623 on the 5-let task vs the CNN's 0.913. Equal-scale embeddings leave the nucleotide model at 0.50. | Gemini predicted > 0.88 (contradicted); Claude's suggested fixes also did not suffice. |
| Why does CNN transfer vary across species? (Obs 10) | AUC follows GC3 perfectly (ρ = 1.0 over 7 genomes). Phase contrast as such does not explain it: Staphylococcus has more contrast than E. coli but a reversed GC3 skew (V5). | Gemini's alternative (GC3 amplification) and DeepSeek supported. Claude's "weaker phase contrast in low-GC" contradicted. ChatGPT's "GC alone unlikely" not supported. |
| Shuffle artefacts cap the AUC? (Obs 2) | No shuffle was identical to its source: 0 of 45,000 (V2) | Claude's alternative contradicted. |

## Shared reasoning error

All four tools took the within-class project R² of the top disease words (0.30–0.70) as evidence that those words are lab markers. But the median R² over all 2,080 6-mers is 0.65 (step 07). These words are ordinary, not special. The conclusion is still right, but it rests on the null tests, not on R².

## Factual slips

- Gemini misquoted the R² range as 0.52–0.70; the table shows 0.296–0.703.
- Gemini called CTAGAG Dam-linked; the Dam site is GATC.
- DeepSeek called several non-palindromic 4-mers known restriction motifs.
- DeepSeek explained over-represented words by avoidance of CCG contexts, although CGCC is itself over-represented.

## What the AI explanations contributed

- **A real modelling flaw.** Claude's diagnosis and Gemini's collapse explanation pointed to the transformers ignoring position. V1 confirmed it, and it traces to our set-up: positional embeddings started about 50× weaker than token embeddings.
- **Three decisive tests we then ran:** the codon-box test (V6), the period controls (V3) and the identical-shuffle count (V2).
- **One prediction that failed when tested:** the convolutional stem.

Agreement between tools was not a reliable guide. All four agreed on the R² reasoning, and it was the shared error.
