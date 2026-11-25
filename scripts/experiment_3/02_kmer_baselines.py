"""
Experiment 3 - Step 02: k-mer baselines and PCA for real vs shuffled DNA
========================================================================

Tasks (for each window length L)
    real_vs_mono : real windows vs mononucleotide shuffles (same A/C/G/T counts)
    real_vs_di   : real windows vs dinucleotide shuffles   (same 2-mer counts)

Features
    Canonical k-mer frequencies (k-mer and its reverse complement merged),
    k = 1..6. Built-in sanity checks:
        real_vs_mono at k=1      -> chance (1-mer counts identical by construction)
        real_vs_di   at k=1, 2   -> chance (2-mer counts identical by construction)
    Anything clearly above 0.5 elsewhere is order the shuffle destroyed.

Models (fixed hyper-parameters, no tuning)
    LR : StandardScaler + LogisticRegression (lbfgs, C=1)
    RF : RandomForest (200 trees, min_samples_leaf=5)   [--no-rf to skip]

Evaluation
    Train on Experiment 1's 80 training genomes, evaluate on the 20 test genomes.
    The protocol is fixed in advance and nothing is tuned on the test genomes.
    95% CI for test AUC by resampling test GENOMES (windows of a genome move together).

PCA
    Per L, PCA (fit on training windows) of k=3 and k=6 frequencies; test windows
    plotted coloured by real / mono / di. Explained variance saved.

Inputs
    data/processed/experiment_3/windows_L{L}.tsv.gz   (step 01)

Outputs (analysis/experiment_3/kmer_baselines/)
    results.csv            task x L x k x model: test AUC, CI, accuracy
    pca_variance.csv
    auc_vs_k.png           test AUC vs k, one panel per task, one line per L (LR)
    pca_L{L}_k{k}.png
    report.md

Run from the repository root:
    python scripts/experiment_3/02_kmer_baselines.py
    python scripts/experiment_3/02_kmer_baselines.py --no-rf          # fast pass
    python scripts/experiment_3/02_kmer_baselines.py --lengths 200 1000
"""

import argparse
import gzip
import os
import time
import warnings

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, roc_auc_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

# --------------------------------------------------
# Configuration
# --------------------------------------------------

DATA_DIR = "data/processed/experiment_3"
OUTPUT_DIR = "analysis/experiment_3/kmer_baselines"
RANDOM_STATE = 42
K_VALUES = [1, 2, 3, 4, 5, 6]
ORDER_OF = {"mono": 1, "di": 2, "tri": 3, "tetra": 4, "penta": 5, "hexa": 6}
TITLE_OF = {"mono": "Real vs mononucleotide shuffle", "di": "Real vs dinucleotide shuffle",
            "tri": "Real vs 3-let shuffle", "tetra": "Real vs 4-let shuffle",
            "penta": "Real vs 5-let shuffle", "hexa": "Real vs 6-let shuffle"}
PCA_K = [3, 6]
N_BOOT = 200

parser = argparse.ArgumentParser()
parser.add_argument("--lengths", type=int, nargs="+", default=[200, 1000, 5000])
parser.add_argument("--no-rf", action="store_true")
parser.add_argument("--data-dir", default=None, help="Default data/processed/experiment_3")
parser.add_argument("--out-dir", default=None, help="Default analysis/experiment_3/kmer_baselines")
args = parser.parse_args()

if args.data_dir:
    DATA_DIR = args.data_dir
if args.out_dir:
    OUTPUT_DIR = args.out_dir
os.makedirs(OUTPUT_DIR, exist_ok=True)
rng = np.random.default_rng(RANDOM_STATE)

# Reference palette (validated: blue / orange / aqua, light surface).
COLORS = {"c1": "#2a78d6", "c2": "#eb6834", "c3": "#1baf7a"}
INK, INK2, MUTED, GRID, AXIS, SURFACE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"


# --------------------------------------------------
# k-mer features (vectorised; all windows of one file share length L)
# --------------------------------------------------

LUT = np.full(256, 255, dtype=np.uint8)
for i, ch in enumerate(b"ACGT"):
    LUT[ch] = i


def encode(seqs):
    arr = np.frombuffer("".join(seqs).encode(), dtype=np.uint8)
    codes = LUT[arr].reshape(len(seqs), -1)
    if (codes == 255).any():
        raise ValueError("Non-ACGT symbol found; step 01 should have excluded these.")
    return codes


def canonical_map(k):
    """Column index -> canonical column index (k-mer merged with its reverse complement)."""
    n = 4 ** k
    idx = np.arange(n)
    digits = np.array([(idx // 4 ** (k - 1 - j)) % 4 for j in range(k)])   # k x n
    rc_digits = 3 - digits[::-1]
    rc = (rc_digits * (4 ** np.arange(k - 1, -1, -1))[:, None]).sum(axis=0)
    canon = np.minimum(idx, rc)
    uniq, inverse = np.unique(canon, return_inverse=True)
    return inverse, len(uniq)


def kmer_freqs(codes, k, chunk=4000):
    n, L = codes.shape
    m = L - k + 1
    inv, n_canon = canonical_map(k)
    out = np.zeros((n, n_canon), dtype=np.float32)
    weights = 4 ** np.arange(k - 1, -1, -1)
    for s in range(0, n, chunk):
        c = codes[s:s + chunk].astype(np.int64)
        idx = np.zeros((c.shape[0], m), dtype=np.int64)
        for j in range(k):
            idx += c[:, j:j + m] * weights[j]
        rows = np.repeat(np.arange(c.shape[0]), m)
        raw = np.bincount(rows * 4 ** k + idx.ravel(),
                          minlength=c.shape[0] * 4 ** k).reshape(c.shape[0], 4 ** k)
        canon = np.zeros((c.shape[0], n_canon), dtype=np.float64)
        np.add.at(canon.T, inv, raw.T)
        out[s:s + chunk] = canon / m
    return out


# --------------------------------------------------
# Models and metrics
# --------------------------------------------------

def make_models():
    models = {"LR": Pipeline([("scaler", StandardScaler()),
                              ("clf", LogisticRegression(max_iter=2000, C=1.0))])}
    if not args.no_rf:
        models["RF"] = RandomForestClassifier(n_estimators=200, min_samples_leaf=5,
                                              max_features="sqrt", n_jobs=-1,
                                              random_state=RANDOM_STATE)
    return models


def genome_bootstrap_auc(y, s, genomes):
    uniq = np.unique(genomes)
    pos = {g: np.where(genomes == g)[0] for g in uniq}
    vals = []
    for _ in range(N_BOOT):
        pick = rng.choice(uniq, size=len(uniq), replace=True)
        ix = np.concatenate([pos[g] for g in pick])
        if len(np.unique(y[ix])) == 2:
            vals.append(roc_auc_score(y[ix], s[ix]))
    return np.percentile(vals, [2.5, 97.5])


# --------------------------------------------------
# Plot helpers
# --------------------------------------------------

def style_axes(ax):
    ax.set_facecolor(SURFACE)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(AXIS)
    ax.tick_params(colors=MUTED, labelcolor=INK2, labelsize=9)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


# --------------------------------------------------
# Run
# --------------------------------------------------

results, pca_rows = [], []
plot_data = {}

for L in args.lengths:
    path = os.path.join(DATA_DIR, f"windows_L{L}.tsv.gz")
    if not os.path.exists(path):
        print(f"Skipping L={L}: {path} not found.")
        continue
    t0 = time.time()
    df = pd.read_csv(path, sep="\t", usecols=["sample_id", "split", "window_id", "kind", "seq"])
    codes = encode(df["seq"].tolist())
    df = df.drop(columns="seq")
    print(f"\n=== L={L}: {len(df)} sequences "
          f"({df['kind'].value_counts().to_dict()}) loaded in {time.time() - t0:.0f}s", flush=True)

    split = df["split"].to_numpy()
    kind = df["kind"].to_numpy()
    genomes = df["sample_id"].to_numpy()

    for k in K_VALUES:
        t0 = time.time()
        X = kmer_freqs(codes, k)

        negs = sorted([kd for kd in np.unique(kind) if kd != "real"], key=lambda x: ORDER_OF[x])
        for task, neg in [(f"real_vs_{n}", n) for n in negs]:
            sel = (kind == "real") | (kind == neg)
            y = (kind[sel] == "real").astype(int)
            tr, te = split[sel] == "train", split[sel] == "test"
            Xs, gs = X[sel], genomes[sel]
            for name, model in make_models().items():
                t1 = time.time()
                model.fit(Xs[tr], y[tr])
                s = model.predict_proba(Xs[te])[:, 1]
                auc = roc_auc_score(y[te], s)
                lo, hi = genome_bootstrap_auc(y[te], s, gs[te])
                results.append({"length": L, "k": k, "task": task, "model": name,
                                "n_features": X.shape[1], "n_train": int(tr.sum()),
                                "n_test": int(te.sum()), "test_auc": auc,
                                "auc_ci_low": lo, "auc_ci_high": hi,
                                "test_accuracy": accuracy_score(y[te], (s >= 0.5).astype(int))})
                print(f"  L={L:5d} k={k} {task:13s} {name}: AUC {auc:.3f} "
                      f"[{lo:.3f}, {hi:.3f}] ({time.time() - t1:.0f}s)", flush=True)

        if k in PCA_K:
            tr_all = split == "train"
            pca = PCA(n_components=10, random_state=RANDOM_STATE)
            scaler = StandardScaler().fit(X[tr_all])
            pca.fit(scaler.transform(X[tr_all]))
            Z = pca.transform(scaler.transform(X[split == "test"]))
            for i, v in enumerate(pca.explained_variance_ratio_):
                pca_rows.append({"length": L, "k": k, "pc": i + 1, "explained_variance": v})
            plot_data[(L, k)] = (Z[:, :2], kind[split == "test"], pca.explained_variance_ratio_[:2])
        print(f"  (k={k} total {time.time() - t0:.0f}s)", flush=True)

res = pd.DataFrame(results)
res.to_csv(os.path.join(OUTPUT_DIR, "results.csv"), index=False)
pd.DataFrame(pca_rows).to_csv(os.path.join(OUTPUT_DIR, "pca_variance.csv"), index=False)


# --------------------------------------------------
# Figures
# --------------------------------------------------

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # AUC vs k: one panel per task, one line per window length (LR)
    lengths = sorted(res["length"].unique())
    line_colors = [COLORS["c1"], COLORS["c2"], COLORS["c3"]]
    markers = ["o", "s", "^"]
    tasks = sorted(res["task"].unique(), key=lambda t: ORDER_OF[t.replace("real_vs_", "")])
    fig, axes = plt.subplots(1, len(tasks), figsize=(4.6 * len(tasks), 4), sharey=True,
                             facecolor=SURFACE, squeeze=False)
    axes = axes[0]
    for ax, task in zip(axes, tasks):
        title = TITLE_OF[task.replace("real_vs_", "")]
        o = ORDER_OF[task.replace("real_vs_", "")]
        ax.axvspan(0.7, o + 0.5, color=GRID, alpha=0.5, linewidth=0)   # k <= order: chance by construction
        style_axes(ax)
        ax.axhline(0.5, color=AXIS, linewidth=1, linestyle="--")
        for i, L in enumerate(lengths):
            d = res[(res.task == task) & (res.length == L) & (res.model == "LR")].sort_values("k")
            col = line_colors[i % 3]
            ax.fill_between(d["k"], d["auc_ci_low"], d["auc_ci_high"], color=col, alpha=0.12, linewidth=0)
            ax.plot(d["k"], d["test_auc"], color=col, linewidth=2, marker=markers[i % 3],
                    markersize=8, markeredgecolor=SURFACE, markeredgewidth=2, label=f"{L} bp")
        ax.set_title(title, color=INK, fontsize=11, loc="left")
        ax.set_xlabel("k-mer size", color=INK2)
        ax.set_xticks(K_VALUES)
        ax.set_xlim(0.7, 6.5)
        ax.set_ylim(0.35, 1.02)
    axes[0].set_ylabel("Test ROC-AUC (logistic regression)", color=INK2)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, title="window length", frameon=False, fontsize=9,
               title_fontsize=9, labelcolor=INK2, loc="upper right", ncol=len(labels))
    fig.suptitle("How much order does DNA carry beyond composition?  "
                 "(shaded: k-mer sizes the shuffle preserves, chance by construction)",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(OUTPUT_DIR, "auc_vs_k.png"), dpi=150, facecolor=SURFACE)
    plt.close(fig)

    # PCA scatter per (L, k)
    for (L, k), (Z, kinds, ev) in plot_data.items():
        fig, ax = plt.subplots(figsize=(5.5, 5), facecolor=SURFACE)
        style_axes(ax)
        idx = rng.permutation(len(Z))[:6000]          # thin for readability
        # Real vs the lowest-order and highest-order shuffle present (3 classes max).
        present = sorted([x for x in np.unique(kinds) if x != "real"], key=lambda x: ORDER_OF[x])
        show = ["real"] + ([present[0], present[-1]] if len(present) > 1 else present)
        styles = [(COLORS["c1"], "o"), (COLORS["c2"], "s"), (COLORS["c3"], "^")]
        for kd, (col, mk) in zip(show, styles):
            lab = kd if kd == "real" else f"{kd} shuffle"
            m = kinds[idx] == kd
            ax.scatter(Z[idx][m, 0], Z[idx][m, 1], s=10, color=col, marker=mk, alpha=0.45,
                       linewidths=0, label=lab)
        ax.set_xlabel(f"PC1 ({ev[0]:.0%} of variance)", color=INK2)
        ax.set_ylabel(f"PC2 ({ev[1]:.0%} of variance)", color=INK2)
        ax.set_title(f"PCA of {k}-mer frequencies, {L} bp windows (test genomes)",
                     color=INK, fontsize=10, loc="left")
        ax.legend(frameon=False, fontsize=9, labelcolor=INK2, markerscale=2)
        fig.tight_layout()
        fig.savefig(os.path.join(OUTPUT_DIR, f"pca_L{L}_k{k}.png"), dpi=150, facecolor=SURFACE)
        plt.close(fig)
except ImportError:
    print("matplotlib not available; skipping figures.")


# --------------------------------------------------
# Report
# --------------------------------------------------

def md(frame):
    cols = [str(c) for c in frame.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in frame.iterrows():
        out.append("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r) + " |")
    return "\n".join(out)


pivot = res.pivot_table(index=["task", "model", "length"], columns="k", values="test_auc").reset_index()
pivot.columns = [str(c) if not isinstance(c, int) else f"k={c}" for c in pivot.columns]

checks = []
for task in sorted(res["task"].unique(), key=lambda t: ORDER_OF[t.replace("real_vs_", "")]):
    o = ORDER_OF[task.replace("real_vs_", "")]
    ks = [k for k in K_VALUES if k <= o]
    d = res[(res.task == task) & (res.k.isin(ks))]
    checks.append(f"- {task}, k in {ks}: AUC range {d.test_auc.min():.3f}–{d.test_auc.max():.3f} "
                  f"(should be ~0.5 by construction)")

with open(os.path.join(OUTPUT_DIR, "report.md"), "w") as fh:
    fh.write("\n".join([
        "# Experiment 3 — Step 02: k-mer baselines, real vs shuffled", "",
        "Train: 80 training genomes. Test: 20 held-out genomes. CI: bootstrap over test genomes.", "",
        "## Sanity checks", "", *checks, "",
        "## Test ROC-AUC", "", md(pivot), "",
        "Figures: `auc_vs_k.png`, `pca_L*_k*.png`.", "",
    ]))

pd.set_option("display.width", 160)
print("\n=== SANITY CHECKS ===")
print("\n".join(checks))
print("\n=== TEST ROC-AUC (rows: task / model / length; columns: k) ===")
print(pivot.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print(f"\nOutputs written to {OUTPUT_DIR}/")
