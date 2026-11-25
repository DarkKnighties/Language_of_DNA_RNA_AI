"""
Experiment 4 - Step 02: statistics of the DNA "language" (brief Task 2)
=======================================================================

Questions
    A. Vocabulary and sparsity: how many of the possible words actually occur,
       in a 200 bp read, a 1 kb window, a 100 kb window and a whole genome, as k grows?
       (the "combinatorial explosion" from 64 3-mers to 32,896 canonical 8-mers)
    B. Word frequency distribution (rank-frequency, Zipf-style), compared with
       what the base composition alone would give.
    C. Grammar as predictability: block entropy H_k and the conditional entropy
       h_k = H_k - H_(k-1), the uncertainty (bits) of the next letter given the
       previous k-1 letters. Random DNA = 2 bits.
    D. Common, rare and surprising words: most/least frequent words, and words most
       over/under-represented relative to a Markov model that already knows all
       (k-1)-mer counts (observed/expected, Karlin's ratio). Words matched to known
       E. coli elements (Dam GATC, Chi, REP, tRNA arms, promoter boxes, RBS).
    E. Disease words: k-mers whose genome frequency differs between HP and NHP,
       how many exceed a PROJECT-level permutation null (labels shuffled between
       whole BioProjects, which keeps the lab structure), and whether the top words
       behave like lab markers (projects of the same class disagree).
       Also: words present in (almost) every HP genome and (almost) no NHP genome.
    F. Baseline statistics per class: genome length, GC, vocabulary richness.

Inputs
    data/processed/experiment_4/genome_kmer_counts.npz        (step 01)
    FASTA files (via the Experiment 1 inventory) for the sparsity windows
    analysis/experiment_2/lineage/lineage_table.csv            (project, phylogroup)

Statistics use the 80 TRAINING genomes only (the 20 test genomes stay unseen),
except the sparsity table, which samples windows from 10 training genomes.

Outputs (analysis/experiment_4/word_statistics/)
    vocabulary_sparsity.csv, sparsity_vs_k.png
    zipf.png
    entropy.csv, entropy.png
    words_k{4,6,8}.csv          every canonical word: count, frequency, O/E, known-element match
    top_words.md                most frequent / rarest / over- / under-represented words per k
    disease_words_k{6,8}.csv    HP vs NHP test per word + within-class project spread
    disease_null.csv            significant-word counts: real labels vs project-level permutations
    volcano_k6.png
    class_statistics.csv
    report.md

Run from the repository root:
    python scripts/experiment_4/02_word_statistics.py
    python scripts/experiment_4/02_word_statistics.py --perms 200
Runtime: ~5-10 min.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lang_common import (ANALYSIS_DIR, COLORS, CORPUS_DIR, INK, INK2, MUTED, RANDOM_STATE,  # noqa: E402
                         SURFACE, AXIS, canonical_map, count_kmers_1d, decode_kmer, encode_one, get_plt,
                         load_genome_table, md_table, read_fasta, revcomp, sample_windows, style_ax)

parser = argparse.ArgumentParser()
parser.add_argument("--perms", type=int, default=100, help="Project-level label permutations for the null.")
parser.add_argument("--sparsity-genomes", type=int, default=10)
parser.add_argument("--out-dir", default=os.path.join(ANALYSIS_DIR, "word_statistics"))
args = parser.parse_args()
os.makedirs(args.out_dir, exist_ok=True)
rng = np.random.default_rng(RANDOM_STATE)
plt = get_plt()

KNOWN = {
    "Dam methylation site (GATC)": ["GATC"],
    "CTAG (avoided in E. coli)": ["CTAG"],
    "Chi recombination site": ["GCTGGTGG"],
    "REP palindrome": ["GCCGGATGCGGCGTGAACGCCTTATCCGGCCTAC", "GCCTGATGCGACGCTGGCGCGTCTTATCAGGCCTAC",
                       "GCCGGATGCGGCGTAAACGCCTTATCCGGCCTAC"],
    "tRNA D-arm": ["AGCTCAGTTGGTAGAGC"],
    "tRNA T-arm": ["GGTTCGAATCC"],
    "Promoter -10 box": ["TATAAT"],
    "Promoter -35 box": ["TTGACA"],
    "Shine-Dalgarno (RBS)": ["AGGAGG"],
    "Stop codons": ["TAA", "TAG", "TGA"],
}


def known_match(word):
    """Name of a known element containing the word (either strand), or ''. Words shorter than 4 are not matched."""
    hits = []
    for name, seqs in KNOWN.items():
        for s in seqs:
            if len(word) > len(s):
                continue
            if word in s or revcomp(word) in s:
                if len(word) >= 4 or len(s) == len(word):
                    hits.append(name)
                    break
    return "; ".join(hits)


# --------------------------------------------------
# Load
# --------------------------------------------------

npz_path = os.path.join(CORPUS_DIR, "genome_kmer_counts.npz")
if not os.path.exists(npz_path):
    sys.exit(f"ERROR: {npz_path} not found. Run step 01 first.")
Z = np.load(npz_path, allow_pickle=True)
ids = list(Z["sample_ids"])
MAXK = max(int(k.split("k")[1]) for k in Z.files if k.startswith("counts_k"))
g = load_genome_table().set_index("sample_id").loc[ids].reset_index()
train = (g["split"] == "train").to_numpy()
gt = g[train].reset_index(drop=True)
print(f"Genomes: {len(g)} ({train.sum()} train used for statistics); k up to {MAXK}", flush=True)


def raw_counts(k, rows=None):
    c = Z[f"counts_k{k}"].astype(np.float64)
    return c if rows is None else c[rows]


def symmetric(c, k):
    """Add reverse-complement counts so each word counts occurrences on both strands."""
    idx = np.arange(4 ** k)
    digits = np.array([(idx // 4 ** (k - 1 - j)) % 4 for j in range(k)])
    rc = ((3 - digits[::-1]) * (4 ** np.arange(k - 1, -1, -1))[:, None]).sum(axis=0)
    return c + c[..., rc]


def canonical_counts(c, k):
    canon, cols = canonical_map(k)
    remap = np.full(4 ** k, -1)
    remap[cols] = np.arange(len(cols))
    out = np.zeros(c.shape[:-1] + (len(cols),))
    np.add.at(out.T, remap[canon], c.T) if c.ndim == 2 else np.add.at(out, remap[canon], c)
    return out, [decode_kmer(x, k) for x in cols]


# --------------------------------------------------
# A. Vocabulary and sparsity
# --------------------------------------------------

print("A. Vocabulary and sparsity ...", flush=True)
doc_lengths = [200, 1000, 10_000, 100_000]
n_docs = {200: 300, 1000: 200, 10_000: 50, 100_000: 10}
sp_rows = []
sample_genomes = gt.sample(min(args.sparsity_genomes, len(gt)), random_state=RANDOM_STATE)
docs = {L: [] for L in doc_lengths}
for _, r in sample_genomes.iterrows():
    contigs = list(read_fasta(r["fasta_path"]))
    for L in doc_lengths:
        docs[L] += [w for _, _, w in sample_windows(contigs, L, n_docs[L], rng)]
for k in range(1, MAXK + 1):
    canon, cols = canonical_map(k)
    remap = np.full(4 ** k, -1)
    remap[cols] = np.arange(len(cols))
    row = {"k": k, "possible_words": 4 ** k, "canonical_words": len(cols)}
    for L in doc_lengths:
        fr = []
        for w in docs[L]:
            v = count_kmers_1d(encode_one(w), k)
            fr.append(len(np.unique(remap[canon[np.nonzero(v)[0]]])) / len(cols))
        row[f"observed_in_{L}bp"] = float(np.mean(fr)) if fr else np.nan
    cc, _ = canonical_counts(raw_counts(k, train), k)
    row["observed_in_genome"] = float(np.median((cc > 0).mean(axis=1)))
    row["mean_count_per_word_genome"] = float(np.median(cc.sum(axis=1) / len(cols)))
    sp_rows.append(row)
sp = pd.DataFrame(sp_rows)
sp.to_csv(os.path.join(args.out_dir, "vocabulary_sparsity.csv"), index=False)

fig, ax = plt.subplots(figsize=(6.4, 4), facecolor=SURFACE)
style_ax(ax)
for i, col in enumerate([f"observed_in_{L}bp" for L in doc_lengths] + ["observed_in_genome"]):
    lab = col.replace("observed_in_", "").replace("bp", " bp").replace("genome", "whole genome")
    ax.plot(sp["k"], sp[col], marker="o", color=COLORS[i], label=lab)
ax.set_xlabel("Word length k", color=INK2)
ax.set_ylabel("Share of possible words seen", color=INK2)
ax.set_ylim(-0.02, 1.05)
ax.legend(frameon=False, fontsize=8, labelcolor=INK2, title="Document", title_fontsize=8)
ax.set_title("Longer words: most of the vocabulary is never seen in a short document", color=INK, fontsize=10, loc="left")
fig.tight_layout()
fig.savefig(os.path.join(args.out_dir, "sparsity_vs_k.png"), dpi=150, facecolor=SURFACE)
plt.close(fig)


# --------------------------------------------------
# B. Rank-frequency
# --------------------------------------------------

print("B. Rank-frequency ...", flush=True)
base = raw_counts(1, train).sum(axis=0)
base = symmetric(base[None, :], 1)[0]
pbase = base / base.sum()
fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), facecolor=SURFACE)
for ax, k in zip(axes, [4, 6, MAXK]):
    style_ax(ax, grid_axis="both")
    c = symmetric(raw_counts(k, train).sum(axis=0)[None, :], k)[0]
    f = np.sort(c / c.sum())[::-1]
    idx = np.arange(4 ** k)
    digits = np.array([(idx // 4 ** (k - 1 - j)) % 4 for j in range(k)])
    e = np.sort(np.prod(pbase[digits], axis=0))[::-1]
    r = np.arange(1, len(f) + 1)
    ax.loglog(r, f, color=COLORS[0], label="real genomes")
    ax.loglog(r, e, color=COLORS[1], linestyle="--", label="same base composition, no order")
    ax.set_title(f"k = {k}", color=INK, fontsize=10, loc="left")
    ax.set_xlabel("Word rank", color=INK2)
axes[0].set_ylabel("Word frequency", color=INK2)
axes[0].legend(frameon=False, fontsize=8, labelcolor=INK2)
fig.suptitle("Rank-frequency of DNA words: real genomes are far more uneven than composition predicts",
             color=INK, fontsize=11, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(os.path.join(args.out_dir, "zipf.png"), dpi=150, facecolor=SURFACE)
plt.close(fig)


# --------------------------------------------------
# C. Entropy
# --------------------------------------------------

print("C. Entropy ...", flush=True)


def block_entropy(c):
    p = c / c.sum(axis=-1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        return -(np.where(p > 0, p * np.log2(p), 0)).sum(axis=-1)


ent_rows = []
H_prev_pool, H_prev_g = 0.0, np.zeros(train.sum())
for k in range(1, MAXK + 1):
    cg = symmetric(raw_counts(k, train), k)
    Hg = block_entropy(cg)
    Hp = float(block_entropy(cg.sum(axis=0)))
    hg = Hg - H_prev_g
    lab = gt["label"].to_numpy()
    mw = stats.mannwhitneyu(hg[lab == "HP"], hg[lab == "NHP"]) if len(set(lab)) == 2 else None
    ent_rows.append({"k": k, "context_letters": k - 1, "H_k_pooled": Hp, "h_k_pooled": Hp - H_prev_pool,
                     "h_k_genome_median": float(np.median(hg)), "h_k_HP_median": float(np.median(hg[lab == "HP"])),
                     "h_k_NHP_median": float(np.median(hg[lab == "NHP"])),
                     "HP_vs_NHP_p": float(mw.pvalue) if mw else np.nan,
                     "states_per_genome_count": float(np.median(cg.sum(axis=1)) / 4 ** k)})
    H_prev_pool, H_prev_g = Hp, Hg
ent = pd.DataFrame(ent_rows)
ent.to_csv(os.path.join(args.out_dir, "entropy.csv"), index=False)
fig, ax = plt.subplots(figsize=(6.4, 4), facecolor=SURFACE)
style_ax(ax)
ax.plot(ent["context_letters"], ent["h_k_genome_median"], marker="o", color=COLORS[0], label="real genomes (median)")
ax.axhline(2.0, color=AXIS, linestyle="--", linewidth=1)
ax.text(0, 2.0, " random DNA = 2 bits", color=MUTED, fontsize=8, va="bottom")
ax.set_xlabel("Letters of context seen", color=INK2)
ax.set_ylabel("Uncertainty of the next letter (bits)", color=INK2)
ax.set_title("How predictable is the next letter?", color=INK, fontsize=10, loc="left")
fig.tight_layout()
fig.savefig(os.path.join(args.out_dir, "entropy.png"), dpi=150, facecolor=SURFACE)
plt.close(fig)


# --------------------------------------------------
# D. Common, rare and surprising words
# --------------------------------------------------

print("D. Common, rare and surprising words ...", flush=True)
pooled = {k: symmetric(raw_counts(k, train).sum(axis=0)[None, :], k)[0] for k in range(1, MAXK + 1)}
md_parts = []
for k in [kk for kk in (4, 6, 8) if kk <= MAXK]:
    c = pooled[k]
    idx = np.arange(4 ** k)
    prefix, suffix = idx // 4, idx % (4 ** (k - 1))
    middle = (idx // 4) % (4 ** (k - 2))
    E = pooled[k - 1][prefix] * pooled[k - 1][suffix] / np.maximum(pooled[k - 2][middle], 1)
    canon, cols = canonical_map(k)
    words = [decode_kmer(x, k) for x in cols]
    df = pd.DataFrame({"word": words, "count": c[cols], "expected_markov": E[cols]})
    df["frequency"] = df["count"] / c.sum()
    df["obs_over_exp"] = (df["count"] + 1) / (df["expected_markov"] + 1)
    df["log2_oe"] = np.log2(df["obs_over_exp"])
    df["known_element"] = [known_match(w) for w in df["word"]]
    df.to_csv(os.path.join(args.out_dir, f"words_k{k}.csv"), index=False)
    show = ["word", "count", "obs_over_exp", "known_element"]
    md_parts += [f"## k = {k}", "",
                 "Most frequent:", "", md_table(df.nlargest(12, "count")[show], "{:.2f}"), "",
                 "Rarest:", "", md_table(df.nsmallest(12, "count")[show], "{:.2f}"), "",
                 "Most over-represented (observed / Markov expected):", "",
                 md_table(df[df["count"] >= 50].nlargest(12, "log2_oe")[show], "{:.2f}"), "",
                 "Most under-represented:", "",
                 md_table(df[df["expected_markov"] >= 50].nsmallest(12, "log2_oe")[show], "{:.2f}"), ""]
with open(os.path.join(args.out_dir, "top_words.md"), "w") as fh:
    fh.write("# Common, rare and surprising words (80 training genomes, both strands)\n\n"
             "Expected counts come from a Markov model that knows every (k-1)-mer count, so O/E far from 1 "
             "marks a word whose full length matters, not just its parts.\n\n" + "\n".join(md_parts))


# --------------------------------------------------
# E. Disease words
# --------------------------------------------------

print("E. Disease words ...", flush=True)
lab = gt["label"].to_numpy()
proj = gt["project"].to_numpy()
y = (lab == "HP")
projects = np.unique(proj)
proj_label = {p: lab[proj == p][0] for p in projects}
n_hp_proj = sum(1 for p in projects if proj_label[p] == "HP")
mixed = [p for p in projects if len(set(lab[proj == p])) > 1]
null_rows = []


def within_class_project_r2(X):
    """Share of within-class variance explained by project (0 = projects of a class agree; 1 = word tracks the lab)."""
    resid_total = np.zeros(X.shape[1])
    resid_proj = np.zeros(X.shape[1])
    for cl in (True, False):
        Xc = X[y == cl]
        pc = proj[y == cl]
        resid_total += ((Xc - Xc.mean(axis=0)) ** 2).sum(axis=0)
        for p in np.unique(pc):
            Xp = Xc[pc == p]
            resid_proj += ((Xp - Xp.mean(axis=0)) ** 2).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return 1 - resid_proj / resid_total


def count_sig(X, yy, alpha):
    p = stats.mannwhitneyu(X[yy], X[~yy], axis=0).pvalue
    return int((p < alpha).sum()), p


disease_tables = {}
for k in [kk for kk in (6, 8) if kk <= MAXK]:
    cc, words = canonical_counts(raw_counts(k, train), k)
    X = cc / cc.sum(axis=1, keepdims=True)
    keep = (cc > 0).mean(axis=0) >= 0.1
    Xk, wk = X[:, keep], np.array(words)[keep]
    n_sig, p = count_sig(Xk, y, 0.001)
    q = stats.false_discovery_control(np.nan_to_num(p, nan=1.0))
    diff = np.log2((Xk[y].mean(axis=0) + 1e-12) / (Xk[~y].mean(axis=0) + 1e-12))
    pr2 = within_class_project_r2(Xk)
    # random-baseline project R2: median over all words (what an arbitrary word looks like)
    present_hp = (cc[y][:, keep] > 0).mean(axis=0)
    present_nhp = (cc[~y][:, keep] > 0).mean(axis=0)
    df = pd.DataFrame({"word": wk, "log2_HP_over_NHP": diff, "p_mannwhitney": p, "q_bh": q,
                       "within_class_project_R2": pr2, "present_in_HP": present_hp, "present_in_NHP": present_nhp,
                       "known_element": [known_match(w) for w in wk]}).sort_values("p_mannwhitney")
    df.to_csv(os.path.join(args.out_dir, f"disease_words_k{k}.csv"), index=False)
    disease_tables[k] = df
    excl = int(((present_hp >= 0.9) & (present_nhp <= 0.1)).sum() + ((present_nhp >= 0.9) & (present_hp <= 0.1)).sum())
    null_rows.append({"k": k, "labels": "real", "perm": 0, "words_tested": int(keep.sum()),
                      "significant_p<0.001": n_sig, "significant_q<0.05": int((q < 0.05).sum()),
                      "class_exclusive_words": excl})
    print(f"  k={k}: {keep.sum()} words tested; p<0.001: {n_sig}; q<0.05: {(q < 0.05).sum()}; "
          f"class-exclusive: {excl}", flush=True)
    # project-level null: reassign HP/NHP to whole projects, keeping the number of HP projects
    for b in range(args.perms):
        hp_set = set(rng.choice(projects, size=n_hp_proj, replace=False))
        yy = np.array([proj_label_perm in hp_set for proj_label_perm in proj])
        if yy.all() or (~yy).all():
            continue
        n_b, _ = count_sig(Xk, yy, 0.001)
        php = (cc[yy][:, keep] > 0).mean(axis=0)
        pnh = (cc[~yy][:, keep] > 0).mean(axis=0)
        ex_b = int(((php >= 0.9) & (pnh <= 0.1)).sum() + ((pnh >= 0.9) & (php <= 0.1)).sum())
        null_rows.append({"k": k, "labels": "project_permuted", "perm": b + 1, "words_tested": int(keep.sum()),
                          "significant_p<0.001": n_b, "significant_q<0.05": np.nan, "class_exclusive_words": ex_b})
null = pd.DataFrame(null_rows)
null.to_csv(os.path.join(args.out_dir, "disease_null.csv"), index=False)

null_summary = []
for k in sorted(null["k"].unique()):
    real = null[(null.k == k) & (null.labels == "real")].iloc[0]
    perm = null[(null.k == k) & (null.labels == "project_permuted")]
    null_summary.append({
        "k": k, "words_tested": int(real["words_tested"]),
        "significant_real": int(real["significant_p<0.001"]),
        "significant_null_median": float(perm["significant_p<0.001"].median()) if len(perm) else np.nan,
        "significant_null_95pct": float(perm["significant_p<0.001"].quantile(0.95)) if len(perm) else np.nan,
        "share_of_null_at_or_above_real": float((perm["significant_p<0.001"] >= real["significant_p<0.001"]).mean())
        if len(perm) else np.nan,
        "exclusive_real": int(real["class_exclusive_words"]),
        "exclusive_null_median": float(perm["class_exclusive_words"].median()) if len(perm) else np.nan})
null_summary = pd.DataFrame(null_summary)

if 6 in disease_tables:
    df = disease_tables[6]
    fig, ax = plt.subplots(figsize=(6.4, 4.4), facecolor=SURFACE)
    style_ax(ax, grid_axis="both")
    sc = ax.scatter(df["log2_HP_over_NHP"], -np.log10(df["p_mannwhitney"]), c=df["within_class_project_R2"],
                    cmap="viridis", vmin=0, vmax=1, s=6, alpha=0.7, linewidths=0)
    cb = fig.colorbar(sc, ax=ax)
    cb.set_label("Within-class share explained by project", color=INK2, fontsize=8)
    ax.axhline(3, color=AXIS, linestyle="--", linewidth=1)
    ax.set_xlabel("log2 frequency, HP / NHP", color=INK2)
    ax.set_ylabel("-log10 p (Mann-Whitney)", color=INK2)
    ax.set_title("6-mers that differ between HP and NHP genomes", color=INK, fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out_dir, "volcano_k6.png"), dpi=150, facecolor=SURFACE)
    plt.close(fig)


# --------------------------------------------------
# F. Class statistics
# --------------------------------------------------

print("F. Class statistics ...", flush=True)
c1 = raw_counts(1, train)
gc = (c1[:, 1] + c1[:, 2]) / c1.sum(axis=1)
c8, _ = canonical_counts(raw_counts(MAXK, train), MAXK)
cls = pd.DataFrame({"sample_id": gt["sample_id"], "label": lab, "acgt_bases": Z["acgt_bases"][train],
                    "gc": gc, f"distinct_{MAXK}mers": (c8 > 0).sum(axis=1)})
cls.to_csv(os.path.join(args.out_dir, "class_statistics.csv"), index=False)
cls_rows = []
for col in ["acgt_bases", "gc", f"distinct_{MAXK}mers"]:
    a, b = cls.loc[cls.label == "HP", col], cls.loc[cls.label == "NHP", col]
    cls_rows.append({"statistic": col, "HP_median": float(a.median()), "NHP_median": float(b.median()),
                     "p_mannwhitney": float(stats.mannwhitneyu(a, b).pvalue)})
cls_summary = pd.DataFrame(cls_rows)


# --------------------------------------------------
# Report
# --------------------------------------------------

top_dw = []
for k, df in disease_tables.items():
    t = df.head(10)[["word", "log2_HP_over_NHP", "p_mannwhitney", "within_class_project_R2", "known_element"]].copy()
    t.insert(0, "k", k)
    top_dw.append(t)
median_pr2 = {k: float(np.nanmedian(df["within_class_project_R2"])) for k, df in disease_tables.items()}

lines = [
    "# Experiment 4 - Step 02: statistics of the DNA language", "",
    f"Training genomes: {train.sum()} ({(lab == 'HP').sum()} HP, {(lab == 'NHP').sum()} NHP); both strands counted.", "",
    "## A. Vocabulary and sparsity", "",
    "Share of the canonical vocabulary seen at least once, by document length (mean over windows):", "",
    md_table(sp), "",
    "## C. Predictability of the next letter (bits; 2 = random)", "",
    md_table(ent[["k", "context_letters", "h_k_genome_median", "h_k_HP_median", "h_k_NHP_median",
                  "HP_vs_NHP_p", "states_per_genome_count"]]), "",
    "When `states_per_genome_count` drops toward ~10, the entropy estimate starts to be biased low by "
    "finite counts; read the last k with care.", "",
    "## D. Common, rare and surprising words", "", "See `top_words.md` and `words_k*.csv`.", "",
    "## E. Disease words", "",
    "Significant words (Mann-Whitney p < 0.001) with the real labels vs labels reassigned to whole "
    "BioProjects at random (same number of HP projects). If the real count is not above the null, "
    "the 'disease words' are no more than what lab structure alone produces.", "",
    md_table(null_summary, "{:.2f}"), "",
    f"Projects containing both classes among the training genomes: {len(mixed)}.", "",
    "Top words by p-value (within-class project R2 near 1 = projects of the same class disagree, "
    "i.e. the word behaves like a lab marker; median over all tested words: "
    + ", ".join(f"k={k}: {v:.2f}" for k, v in median_pr2.items()) + "):", "",
    md_table(pd.concat(top_dw) if top_dw else pd.DataFrame(), "{:.3g}"), "",
    "## F. Class statistics", "", md_table(cls_summary, "{:.4g}"), "",
    "Figures: `sparsity_vs_k.png`, `zipf.png`, `entropy.png`, `volcano_k6.png`.",
]
with open(os.path.join(args.out_dir, "report.md"), "w") as fh:
    fh.write("\n".join(lines) + "\n")

pd.set_option("display.width", 160)
print("\n" + sp.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print("\n" + ent[["k", "h_k_genome_median", "HP_vs_NHP_p"]].to_string(index=False, float_format=lambda v: f"{v:.4f}"))
print("\n" + null_summary.to_string(index=False))
print(f"\nOutputs written to {args.out_dir}/")
