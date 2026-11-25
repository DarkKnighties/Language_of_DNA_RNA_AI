"""
Experiment 4 - Step 03: word2vec embeddings of DNA words (brief Task 3)
=======================================================================

Question
    In English, words used in similar contexts get similar word2vec vectors
    ("king" ~ "queen"). Does the same happen for DNA words? We need a test where
    the right answer is known but the model is never told it:

    Codons. In genes read in their reading frame, each 3-letter word is a codon.
    Synonymous codons (GAA and GAG both mean glutamate) occur in the same
    protein contexts. If word2vec learns "meaning from context", synonymous
    codons should end up closer than non-synonymous ones, although no one gave
    the model the genetic code.

Corpora (80 training genomes only; step 01 output)
    codon text    : predicted genes, read in frame, one codon per token
    control 1     : the same genes with codons shuffled inside each gene - neighbour context is
                    destroyed but each gene's codon usage is kept (genes that use the same codons
                    still make those codons co-occur)
    control 2     : codons shuffled across all genes - only overall codon counts are kept
    genome text   : random 1 kb windows, non-overlapping k-mers (k = 3, 4, 6), every
                    one of the k reading offsets as a separate sentence (no gene knowledge)

Model
    gensim Word2Vec, skip-gram, window 5, negative sampling 5, no frequent-word
    down-sampling (the vocabulary is tiny), 5 epochs, seed 42. Vector size 32 for
    codons, 64 for longer words. Fixed in advance; not tuned.

Tests
    All similarities are computed on mean-centred vectors (raw cosines are also reported for T1):
    with a 64-word vocabulary every vector shares one big common direction (raw cosines ~0.9).
    T1 synonymous codons: cosine similarity, synonymous vs non-synonymous pairs
       (ROC-AUC of cosine for 'is synonymous', Mann-Whitney p), and nearest-neighbour
       hit rate (is a codon's nearest codon a synonym?) vs chance.
       Run on codon text, codon control, and genome-text 3-mers.
    T2 amino-acid chemistry: same physico-chemical class (hydrophobic / polar /
       charged) among non-synonymous pairs.
    T3 reverse complements: is a word closer to its reverse complement than to a random word?
    T4 spelling: cosine similarity vs Hamming distance (do words that share letters get close?)
    T5 nearest neighbours of probe words.

Outputs
    data/processed/experiment_4/w2v_codon.kv, w2v_codon_control.kv, w2v_genome_k{3,4,6}.kv
    analysis/experiment_4/embeddings/
        codon_similarity.csv     every codon pair: cosine (codon text / control / genome k=3), synonymous?, aa class
        tests.csv                one row per corpus x test
        hamming.csv              mean cosine by Hamming distance
        neighbours.md
        codon_space.png          PCA of codon vectors, coloured by amino-acid class (codon text vs control)
        synonymous_similarity.png
        report.md

Run from the repository root:
    python scripts/experiment_4/03_embeddings.py
    python scripts/experiment_4/03_embeddings.py --workers 8 --epochs 5
    python scripts/experiment_4/03_embeddings.py --reuse-genome-text    # retrain only the codon models (~5 min)
Runtime: ~5-15 min on CPU.
"""

import argparse
import gzip
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lang_common import (AA_CLASS, ANALYSIS_DIR, COLORS, CORPUS_DIR, GENETIC_CODE, INK, INK2,  # noqa: E402
                         RANDOM_STATE, SURFACE, get_plt, md_table, revcomp, style_ax, tokenize)

try:
    from gensim.models import Word2Vec
except ImportError:
    sys.exit("ERROR: gensim is required:  pip install gensim")

parser = argparse.ArgumentParser()
parser.add_argument("--genome-k", type=int, nargs="+", default=[3, 4, 6])
parser.add_argument("--epochs", type=int, default=5)
parser.add_argument("--workers", type=int, default=4)
parser.add_argument("--window-length", type=int, default=1000, help="Which step-01 window file to use.")
parser.add_argument("--out-dir", default=os.path.join(ANALYSIS_DIR, "embeddings"))
parser.add_argument("--reuse-genome-text", action="store_true",
                    help="Load the genome-text vectors saved by an earlier run instead of retraining them.")
args = parser.parse_args()
os.makedirs(args.out_dir, exist_ok=True)
rng = np.random.default_rng(RANDOM_STATE)
plt = get_plt()
t_start = time.time()


def train_w2v(sentences, size, name):
    t0 = time.time()
    m = Word2Vec(sentences=sentences, vector_size=size, window=5, min_count=1, sg=1, negative=5,
                 sample=0, epochs=args.epochs, workers=args.workers, seed=RANDOM_STATE)
    m.wv.save(os.path.join(CORPUS_DIR, f"w2v_{name}.kv"))
    n_tok = sum(len(s) for s in sentences)
    print(f"  {name}: {len(sentences):,} sentences, {n_tok:,} tokens, vocab {len(m.wv)} "
          f"({time.time() - t0:.0f}s)", flush=True)
    return m.wv


def cos_matrix(wv, words, center=False):
    """Cosine similarity. center=True subtracts the mean vector first: with a tiny vocabulary every
    word2vec vector shares a large common direction (raw cosines all ~0.9), which hides structure."""
    V = np.array([wv[w] for w in words], dtype=float)
    if center:
        V = V - V.mean(axis=0, keepdims=True)
    V = V / np.linalg.norm(V, axis=1, keepdims=True)
    return V @ V.T


# --------------------------------------------------
# Corpora
# --------------------------------------------------

genes_path = os.path.join(CORPUS_DIR, "genes.tsv.gz")
win_path = os.path.join(CORPUS_DIR, f"windows_L{args.window_length}.tsv.gz")
for p in (genes_path, win_path):
    if not os.path.exists(p):
        sys.exit(f"ERROR: {p} not found. Run step 01 first.")

print("Building corpora (training genomes only) ...", flush=True)
genes = pd.read_csv(genes_path, sep="\t", usecols=["split", "seq"])
genes = genes[genes["split"] == "train"]["seq"].tolist()
codon_sents = [tokenize(s, 3) for s in genes]
control_sents = [list(rng.permutation(s)) for s in codon_sents]          # keeps each gene's codon usage
_pool = rng.permutation(np.concatenate([np.array(s) for s in codon_sents]))
_cuts = np.cumsum([len(s) for s in codon_sents])[:-1]
global_sents = [list(x) for x in np.split(_pool, _cuts)]                   # keeps only overall codon counts
del _pool
wins = pd.read_csv(win_path, sep="\t", usecols=["split", "seq"])
wins = wins[wins["split"] == "train"]["seq"].tolist()

print("Training word2vec ...", flush=True)
wv = {"codon text": train_w2v(codon_sents, 32, "codon"),
      "control: shuffled within gene": train_w2v(control_sents, 32, "codon_control"),
      "control: shuffled across genes": train_w2v(global_sents, 32, "codon_control_global")}
for k in args.genome_k:
    kv_path = os.path.join(CORPUS_DIR, f"w2v_genome_k{k}.kv")
    if args.reuse_genome_text and os.path.exists(kv_path):
        from gensim.models import KeyedVectors
        wv[f"genome text k={k}"] = KeyedVectors.load(kv_path)
        print(f"  genome_k{k}: loaded from {kv_path}", flush=True)
        continue
    sents = [tokenize(w, k, offset=o) for w in wins for o in range(k)]
    wv[f"genome text k={k}"] = train_w2v(sents, 32 if k <= 3 else 64, f"genome_k{k}")
del codon_sents, control_sents, global_sents


# --------------------------------------------------
# T1 / T2: codons
# --------------------------------------------------

sense = sorted(c for c, a in GENETIC_CODE.items() if a != "*")
pairs = [(a, b) for i, a in enumerate(sense) for b in sense[i + 1:]]
pair_df = pd.DataFrame(pairs, columns=["codon_a", "codon_b"])
pair_df["aa_a"] = pair_df["codon_a"].map(GENETIC_CODE)
pair_df["aa_b"] = pair_df["codon_b"].map(GENETIC_CODE)
pair_df["synonymous"] = pair_df["aa_a"] == pair_df["aa_b"]
pair_df["same_aa_class"] = pair_df["aa_a"].map(AA_CLASS) == pair_df["aa_b"].map(AA_CLASS)
# synonymous codons usually differ only at the third letter: keep that confound visible
pair_df["differ_only_3rd"] = [a[:2] == b[:2] for a, b in pairs]

test_rows = []
codon_corpora = ["codon text", "control: shuffled within gene", "control: shuffled across genes"] + \
    (["genome text k=3"] if 3 in args.genome_k else [])
short = {"codon text": "codon", "control: shuffled within gene": "within_gene",
         "control: shuffled across genes": "across_genes", "genome text k=3": "genome_k3"}
nn_rows = []
for name, center in [(c, ce) for ce in (True, False) for c in codon_corpora]:
    w = wv[name]
    if not all(c in w for c in sense):
        print(f"  {name}: some codons missing from vocabulary; skipped")
        continue
    C = cos_matrix(w, sense, center=center)
    ix = {c: i for i, c in enumerate(sense)}
    col = "cos_" + short[name] + ("" if center else "_raw")
    pair_df[col] = [C[ix[a], ix[b]] for a, b in pairs]
    syn = pair_df["synonymous"].to_numpy()
    s = pair_df[col].to_numpy()
    # same first two letters, synonymous vs not (removes the 'shared spelling' route)
    m3 = pair_df["differ_only_3rd"].to_numpy()
    auc_3rd = roc_auc_score(syn[m3], s[m3]) if len(set(syn[m3])) == 2 else np.nan
    nonsyn = ~syn
    auc_cls = roc_auc_score(pair_df.loc[nonsyn, "same_aa_class"], s[nonsyn])
    # nearest-neighbour hit rate
    hits, chance = [], []
    for c in sense:
        n_syn = sum(1 for d in sense if d != c and GENETIC_CODE[d] == GENETIC_CODE[c])
        if n_syn == 0:
            continue
        row = C[ix[c]].copy()
        row[ix[c]] = -np.inf
        nn = sense[int(np.argmax(row))]
        hits.append(GENETIC_CODE[nn] == GENETIC_CODE[c])
        chance.append(n_syn / (len(sense) - 1))
        if name == "codon text" and center:
            top = np.argsort(-row)[:3]
            nn_rows.append({"codon": c, "aa": GENETIC_CODE[c],
                            "nearest": ", ".join(f"{sense[t]} ({GENETIC_CODE[sense[t]]}, {row[t]:.2f})" for t in top)})
    test_rows.append({
        "corpus": name, "vectors": "centred" if center else "raw", "pairs": len(s), "synonymous_pairs": int(syn.sum()),
        "mean_cos_synonymous": float(s[syn].mean()), "mean_cos_other": float(s[~syn].mean()),
        "T1_auc_synonymous": float(roc_auc_score(syn, s)),
        "T1_p": float(stats.mannwhitneyu(s[syn], s[~syn], alternative="greater").pvalue),
        "T1_auc_same_first_two_letters": float(auc_3rd),
        "T1_nn_hit_rate": float(np.mean(hits)), "T1_nn_chance": float(np.mean(chance)),
        "T2_auc_same_aa_class": float(auc_cls)})
pair_df.to_csv(os.path.join(args.out_dir, "codon_similarity.csv"), index=False)


# --------------------------------------------------
# T3 / T4: reverse complements and spelling (genome text)
# --------------------------------------------------

ham_rows = []
for k in args.genome_k:
    name = f"genome text k={k}"
    w = wv[name]
    words = sorted(w.index_to_key)
    C = cos_matrix(w, words, center=True)
    ix = {x: i for i, x in enumerate(words)}
    rc_cos = np.array([C[ix[x], ix[revcomp(x)]] for x in words if revcomp(x) in ix and revcomp(x) != x])
    rand_cos = C[rng.integers(len(words), size=20000), rng.integers(len(words), size=20000)]
    y = np.r_[np.ones(len(rc_cos)), np.zeros(len(rand_cos))]
    test_rows.append({"corpus": name, "vectors": "centred", "T3_mean_cos_revcomp": float(rc_cos.mean()),
                      "T3_mean_cos_random": float(rand_cos.mean()),
                      "T3_auc_revcomp": float(roc_auc_score(y, np.r_[rc_cos, rand_cos]))})
    A = np.array([[ch for ch in x] for x in words])
    sub = rng.choice(len(words), size=min(len(words), 1500), replace=False)
    for i in sub:
        d = (A[sub] != A[i]).sum(axis=1)
        for h in range(1, k + 1):
            m = d == h
            if m.any():
                ham_rows.append({"k": k, "hamming": h, "cos": float(C[i, sub[m]].mean())})
ham = pd.DataFrame(ham_rows).groupby(["k", "hamming"], as_index=False)["cos"].mean()
ham.to_csv(os.path.join(args.out_dir, "hamming.csv"), index=False)
tests = pd.DataFrame(test_rows)
tests.to_csv(os.path.join(args.out_dir, "tests.csv"), index=False)


# --------------------------------------------------
# T5: neighbours of probe words
# --------------------------------------------------

probes = {6: ["GATCGC", "GGATGC", "GCGGCG", "GTTCGA", "TTCGAA", "CTGGTG", "TATAAT", "AGGAGG", "TTGACA"],
          4: ["GATC", "CTAG", "GCGC", "TTAA", "AGGA"]}
nb_lines = ["# Nearest neighbours (cosine)", "", "## Codon text (in-frame genes)", "",
            md_table(pd.DataFrame(nn_rows)) if nn_rows else "(none)", ""]
for k, plist in probes.items():
    name = f"genome text k={k}"
    if name not in wv:
        continue
    rows = []
    for p in plist:
        if p in wv[name]:
            rows.append({"word": p, "nearest": ", ".join(f"{a} ({b:.2f})" for a, b in wv[name].most_similar(p, topn=5))})
    nb_lines += [f"## {name}", "", md_table(pd.DataFrame(rows)) if rows else "(none)", ""]
with open(os.path.join(args.out_dir, "neighbours.md"), "w") as fh:
    fh.write("\n".join(nb_lines))


# --------------------------------------------------
# Figures
# --------------------------------------------------

cls_colors = {"hydrophobic": COLORS[0], "polar": COLORS[2], "positive": COLORS[1], "negative": COLORS[3]}
panels = [c for c in ["codon text", "control: shuffled within gene", "control: shuffled across genes"] if c in wv]
fig, axes = plt.subplots(1, len(panels), figsize=(6 * len(panels), 5), facecolor=SURFACE, squeeze=False)
for ax, name in zip(axes[0], panels):
    style_ax(ax, grid_axis=None)
    V = np.array([wv[name][c] for c in sense])
    P = PCA(2, random_state=RANDOM_STATE).fit_transform(V)
    for (x, yv), c in zip(P, sense):
        aa = GENETIC_CODE[c]
        ax.text(x, yv, aa, color=cls_colors[AA_CLASS[aa]], fontsize=10, ha="center", va="center", fontweight="bold")
    ax.set_xlim(P[:, 0].min() - 0.3, P[:, 0].max() + 0.3)
    ax.set_ylim(P[:, 1].min() - 0.3, P[:, 1].max() + 0.3)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(name + " - each letter is one codon, written as its amino acid", color=INK, fontsize=9, loc="left")
handles = [plt.Line2D([], [], marker="s", linestyle="none", color=v, label=k) for k, v in cls_colors.items()]
fig.legend(handles=handles, frameon=False, fontsize=8, labelcolor=INK2, loc="lower center", ncol=4)
fig.suptitle("word2vec codon space (PCA): do synonymous codons sit together?", color=INK, fontsize=11, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0.06, 1, 0.94))
fig.savefig(os.path.join(args.out_dir, "codon_space.png"), dpi=150, facecolor=SURFACE)
plt.close(fig)

cos_cols = [c for c in pair_df.columns if c.startswith("cos_") and not c.endswith("_raw")]
fig, ax = plt.subplots(figsize=(7, 4), facecolor=SURFACE)
style_ax(ax)
pos = 0
ticks, labels = [], []
for i, ccol in enumerate(cos_cols):
    for j, syn in enumerate([True, False]):
        vals = pair_df.loc[pair_df["synonymous"] == syn, ccol]
        bp = ax.boxplot(vals, positions=[pos], widths=0.6, patch_artist=True, showfliers=False)
        for b in bp["boxes"]:
            b.set_facecolor(COLORS[0] if syn else COLORS[7])
            b.set_alpha(0.8)
        for part in ("medians",):
            for m in bp[part]:
                m.set_color(INK)
        pos += 1
    ticks.append(pos - 1.5)
    labels.append(ccol.replace("cos_", "").replace("_", " "))
    pos += 0.8
ax.set_xticks(ticks)
ax.set_xticklabels(labels)
ax.set_ylabel("Cosine similarity", color=INK2)
handles = [plt.Line2D([], [], marker="s", linestyle="none", color=COLORS[0], label="synonymous pairs"),
           plt.Line2D([], [], marker="s", linestyle="none", color=COLORS[7], label="other pairs")]
ax.legend(handles=handles, frameon=False, fontsize=8, labelcolor=INK2)
ax.set_title("Synonymous vs other codon pairs (cosine of mean-centred word2vec vectors)", color=INK, fontsize=10, loc="left")
fig.tight_layout()
fig.savefig(os.path.join(args.out_dir, "synonymous_similarity.png"), dpi=150, facecolor=SURFACE)
plt.close(fig)


# --------------------------------------------------
# Report
# --------------------------------------------------

t1 = tests[tests["T1_auc_synonymous"].notna()][["corpus", "vectors", "mean_cos_synonymous", "mean_cos_other", "T1_auc_synonymous",
                                                 "T1_p", "T1_auc_same_first_two_letters", "T1_nn_hit_rate",
                                                 "T1_nn_chance", "T2_auc_same_aa_class"]]
t3 = tests[tests["T3_auc_revcomp"].notna()][["corpus", "T3_mean_cos_revcomp", "T3_mean_cos_random", "T3_auc_revcomp"]]
lines = ["# Experiment 4 - Step 03: word2vec embeddings of DNA words", "",
         "Training genomes only. Skip-gram, window 5, 5 epochs, fixed in advance.", "",
         "## T1-T2: codons (AUC 0.5 = no relation between cosine and the property)", "",
         md_table(t1, "{:.3g}"), "",
         "`T1_auc_same_first_two_letters` compares synonymous and non-synonymous codons that share their "
         "first two letters, so shared spelling cannot explain the difference.", "",
         "## T3: reverse complements", "", md_table(t3), "",
         "## T4: cosine by Hamming distance", "", md_table(ham.pivot(index="hamming", columns="k", values="cos").reset_index()), "",
         "Nearest neighbours: `neighbours.md`. Figures: `codon_space.png`, `synonymous_similarity.png`.", ""]
with open(os.path.join(args.out_dir, "report.md"), "w") as fh:
    fh.write("\n".join(lines))
pd.set_option("display.width", 180)
print("\n" + t1.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print("\n" + t3.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print(f"\nDone in {(time.time() - t_start) / 60:.1f} min. Outputs in {args.out_dir}/")
