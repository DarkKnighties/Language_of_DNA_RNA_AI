"""
Experiment 4 - Step 09: package the results for AI-generated explanations (brief Task 6)
=======================================================================================

The brief asks to (1) ask generative AI tools to interpret the patterns the models
found, (2) compare explanations from different AI systems, and (3) test those
explanations against the computational results.

Design, so the comparison is fair and the verification is real:
  - Every AI tool gets the SAME prompt, in a fresh chat, with no files.
  - The prompt gives OBSERVATIONS only (numbers, words, tables) and never our own
    interpretation (no "codon", "REP", "lab confounding"), so we can check whether
    each tool reaches the explanation the controls support, or a different one.
  - Each tool must give, per observation: an explanation, a confidence, and a test
    that could prove it wrong using genome sequences alone.
  - Answers are saved verbatim; every claim is logged in claims_log.csv and given a
    verdict against our results: supported / contradicted / untested / untestable.

This script writes the prompt with the current numbers (Experiments 1-3 fixed, Experiment 4
read from its result files when they exist) and an empty claim log.

Outputs (docs/ai_explanations/)
    prompt.md          paste everything below the line into each tool
    claims_log.csv     one row per claim (fill in after collecting answers)
    answers/           save each tool's full answer here as <tool>.md

Run from the repository root (after steps 02-08):
    python scripts/experiment_4/09_ai_prompt.py
"""

import os

import pandas as pd

OUT = "docs/ai_explanations"
A = "analysis/experiment_4"
os.makedirs(os.path.join(OUT, "answers"), exist_ok=True)


def read(path):
    p = os.path.join(A, path)
    return pd.read_csv(p) if os.path.exists(p) else None


obs = []

obs.append(("Classifying genomes by label",
            "100 genomes of one bacterial species, 50 labelled 'human-pathogenic' (HP) and 50 'non-pathogenic' (NHP), "
            "collected from a public database. Each genome was described by the frequencies of its 2,080 canonical "
            "6-letter words and a logistic regression predicted the label. Genome-level ROC-AUC:\n\n"
            "| How the genomes were split for testing | AUC |\n|---|---|\n"
            "| Random genome folds | 0.79 |\n"
            "| Whole submitting projects (BioProjects) held out | 0.72 |\n"
            "| Phylogenetic group held out | 0.72 |\n"
            "| Phylogenetic group held out AND genomes from the same submitting projects removed from training | 0.49 |\n"
            "| Same number of genomes removed from training, chosen at random (control) | 0.61-0.65 |\n\n"
            "Also: no BioProject in the database contains both HP and NHP genomes of this species. Within one label, "
            "6-letter words identify the submitting project with AUC 0.86-0.98."))

obs.append(("Real DNA vs shuffled DNA",
            "Random 200 bp windows of real genome were compared with shuffled copies of themselves. A 'k-let shuffle' "
            "keeps the count of every word of length k exactly and randomises everything else. Test ROC-AUC "
            "(20 held-out genomes):\n\n"
            "| Shuffle keeps all words up to length | Logistic regression on 6-letter word counts | 1D convolutional network on raw sequence |\n"
            "|---|---|---|\n| 3 | 0.935 | 0.964 |\n| 4 | 0.826 | 0.934 |\n| 5 | 0.608 | 0.913 |"))

obs.append(("Which features close the gap",
            "Against the 5-letter shuffle (200 bp), feature sets for a logistic regression scored:\n\n"
            "| Features | AUC |\n|---|---|\n"
            "| 6-letter words, strands merged | 0.608 |\n"
            "| 8-letter words, strand-specific (65,536 features) | 0.628 |\n"
            "| Words of length 1-4, counted separately at window positions 0, 1, 2 modulo 3, the three counts sorted "
            "(1,020 features) | 0.882 |\n| Convolutional network | 0.913 |"))

obs.append(("Two kinds of region",
            "Windows were drawn only from inside regions predicted by a gene finder, or only from the stretches "
            "between them. Test AUC against the 4-letter shuffle:\n\n"
            "| Region | Window | 6-letter words | strand-specific 8-letter words | position-mod-3 features | CNN |\n"
            "|---|---|---|---|---|---|\n"
            "| Inside | 100 bp | 0.716 | 0.694 | 0.849 | 0.907 |\n| Inside | 200 bp | 0.856 | 0.851 | 0.965 | 0.965 |\n"
            "| Between | 100 bp | 0.680 | 0.774 | 0.530 | 0.813 |\n| Between | 200 bp | 0.778 | 0.892 | 0.562 | 0.905 |"))

obs.append(("Over-represented words between the regions",
            "The 8-letter words (merged with reverse complement) most over-represented in real 200 bp windows from "
            "between the predicted regions, relative to 4-letter shuffles of the same windows (real / shuffled count):\n\n"
            "GATGCGGC 824/182, CCGCATCC 805/150, ATGCGGCG 773/164, CTGAGCTA 691/111, ATTCGAAC 516/99, "
            "AGGTTCGA 489/89, GGATTCGA 480/108, TCTACCAA 379/76, GCTCTACC 318/66, CCGACCTA 217/42, "
            "GCGCTAGC 145/32, ACTCGGAC 68/9.\n\nInside the predicted regions the strongest enrichment is weaker "
            "(log2 2.0 vs 2.9) and spread over many rare words."))

# ---- Experiment 4 results, when available
t = read("embeddings/tests.csv")
if t is not None and "T1_auc_synonymous" in t:
    d = t[t["T1_auc_synonymous"].notna()]
    if "vectors" in d:
        d = d[d["vectors"] == "centred"]
    rows = "\n".join(f"| {r.corpus} | {r.mean_cos_synonymous:.2f} | {r.mean_cos_other:.2f} | {r.T1_auc_synonymous:.2f} | "
                     f"{r.T1_nn_hit_rate:.2f} (chance {r.T1_nn_chance:.2f}) |" for r in d.itertuples())
    obs.append(("Word embeddings of 3-letter words",
                "word2vec (skip-gram, window 5) was trained on separate corpora of 3-letter words: 'codon text' = predicted "
                "genes read from their start in steps of 3; 'shuffled within gene' = the same words shuffled inside each "
                "gene; 'shuffled across genes' = the same words shuffled across all genes; 'genome text k=3' = random "
                "genome windows cut into 3-letter words at every offset. Pairs of 3-letter words were grouped using the "
                "standard genetic code (same amino acid vs others). Cosines are computed after subtracting the mean "
                "vector.\n\n"
                "| Corpus | mean cosine, same-amino-acid pairs | mean cosine, other pairs | AUC | nearest neighbour codes the same amino acid |\n"
                "|---|---|---|---|---|\n" + rows))

e = read("word_statistics/entropy.csv")
if e is not None:
    obs.append(("Predictability of the next letter",
                "Conditional entropy of the next letter given the previous letters (bits; 2 = random), median over 80 genomes: "
                + ", ".join(f"{int(r.context_letters)} letters: {r.h_k_genome_median:.3f}" for r in e.itertuples())))

for k in (4, 6):
    p = os.path.join(A, f"word_statistics/words_k{k}.csv")
    if os.path.exists(p):
        w = pd.read_csv(p)
        under = w[w["expected_markov"] >= 50].nsmallest(8, "log2_oe")
        over = w[w["count"] >= 50].nlargest(8, "log2_oe")
        obs.append((f"Surprising {k}-letter words",
                    f"Observed / expected counts of {k}-letter words (both strands, 80 genomes), where 'expected' comes "
                    f"from a Markov model that knows every {k - 1}-letter word count.\n\nMost under-represented: "
                    + ", ".join(f"{r.word} {r.obs_over_exp:.2f}" for r in under.itertuples())
                    + "\n\nMost over-represented: " + ", ".join(f"{r.word} {r.obs_over_exp:.2f}" for r in over.itertuples())))
        break

tr = read("transformer/comparison.csv")
if tr is not None:
    tr = tr[tr["length"] == 200]
    piv = tr.pivot_table(index="model", columns="task", values="test_auc")
    obs.append(("Transformers vs convolution",
                "Same real-vs-shuffled task, 200 bp windows, same training protocol. Test AUC:\n\n"
                + piv.reset_index().to_markdown(index=False, floatfmt=".3f")
                + "\n\ntransformer_nt reads one nucleotide per token; transformer_kmer reads overlapping 6-letter words."))

u = read("unseen_genomes/results.csv")
if u is not None:
    piv = u.pivot_table(index=["genome", "gc"], columns=["task", "model"], values="auc")
    piv.columns = [" ".join(c) for c in piv.columns]
    obs.append(("Other species",
                "Models trained only on the first species (real vs shuffled, 200 bp), applied unchanged to other "
                "genomes (gc = GC content). AUC:\n\n" + piv.reset_index().to_markdown(index=False, floatfmt=".3f")))

dw = read("interpret/disease_top_words.csv")
if dw is not None:
    obs.append(("Words the HP/NHP classifier relies on",
                "Top words by logistic-regression coefficient, with 'within-class project R2': the share of variation "
                "among genomes of the SAME label explained by the submitting project.\n\n"
                + dw[["word", "pushes_toward", "freq_HP", "freq_NHP", "within_class_project_R2"]].head(12)
                .to_markdown(index=False, floatfmt=".3g")))

header = """# Prompt for AI-generated explanations (brief Task 6)

Paste everything below the line into each AI tool, in a NEW chat, with no files attached.
Save the full answer verbatim as `answers/<tool>.md` (e.g. chatgpt.md, gemini.md, claude.md, copilot.md).
Record the tool name and model version shown in the app, and the date.

---

"""
intro = """I am analysing bacterial genome sequences with machine learning, treating DNA as text over a 4-letter alphabet. Below are observations from my experiments. All numbers are measured; nothing is hypothetical. Words are DNA k-mers. ROC-AUC 0.5 means chance.

For EACH numbered observation, please give:
1. Your best explanation of what produces the pattern.
2. Your confidence (low / medium / high) and why.
3. At least one alternative explanation.
4. A concrete computational test, using only genome sequences and standard tools, that would distinguish your explanation from the alternative.

Finally, answer in 3-5 sentences: "If DNA is a four-letter language, what did these models learn about its grammar, vocabulary and context, and what did they NOT learn?"

Please do not search the web; answer from your own knowledge.

"""
body = "\n\n".join(f"### Observation {i}: {title}\n\n{text}" for i, (title, text) in enumerate(obs, 1))
with open(os.path.join(OUT, "prompt.md"), "w") as fh:
    fh.write(header + intro + body + "\n")

log = os.path.join(OUT, "claims_log.csv")
if not os.path.exists(log):
    pd.DataFrame(columns=["tool", "model_version", "date", "observation", "claim_id", "claim",
                          "claim_type", "how_tested", "verdict", "evidence"]).to_csv(log, index=False)
    with open(os.path.join(OUT, "README.md"), "w") as fh:
        fh.write("""# AI-generated explanations vs verified results

1. `prompt.md` - identical prompt for every tool (fresh chat, no files, no web search).
2. `answers/<tool>.md` - each tool's full answer, verbatim.
3. `claims_log.csv` - one row per distinct claim:
   - claim_type: mechanism / number / causal / test-proposal / general
   - how_tested: existing result (name the file) / new check (name the script) / literature only
   - verdict: supported / contradicted / partly / untested / untestable with these data
   - evidence: the number or file that decides it
4. Summarise per tool: claims made, supported, contradicted, untestable; and which observations
   every tool got right or wrong. Agreement between tools is not evidence; only the results are.
""")
print(f"Wrote {os.path.join(OUT, 'prompt.md')} with {len(obs)} observations, and {log}.")
