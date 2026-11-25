"""
Experiment 3 - Step 04: What does the CNN use? Feature-based controls
=====================================================================

Step 03: a small CNN separates real DNA from 5-let shuffles far better than
canonical 6-mer frequencies (200 bp: 0.90 vs 0.61; 500 bp: 0.96 vs 0.77).
Two cheap explanations must be ruled in or out before calling that
"structure beyond k-mers":

  H1  Longer / strand-specific words.
      The CNN's first layer sees 9 bp on one strand at a time; canonical
      6-mers merge strands and stop at 6. Test: logistic regression on
      STRAND-SPECIFIC k-mer counts, k = 6, 7, 8 (sparse; up to 65,536 features).
      If 8-mer counts close the gap, the CNN is mostly counting longer words.

  H2  Reading-frame (codon) periodicity.
      ~88% of E. coli is protein-coding; real coding DNA has different
      letter/word usage at codon positions 1, 2, 3. A k-let shuffle keeps the
      k-mer counts but scrambles which frame they sit in. Test: "frame
      features" = n-mer counts (n = 1..4) tallied separately for positions
      0, 1, 2 mod 3, then sorted across the three phases (so the unknown
      reading frame of a window does not matter). 1,020 features.
      If frame features alone get close to the CNN, periodicity is the signal.

Same splits and protocol as step 02 (train 80 genomes, test 20; fixed C;
genome-bootstrap CI).

Inputs
    data/processed/experiment_3/ladder/windows_L{L}.tsv.gz
    analysis/experiment_3/kmer_ladder/results.csv   (canonical 6-mer reference)
    analysis/experiment_3/cnn/results.csv           (CNN reference)

Outputs (analysis/experiment_3/feature_controls/)
    results.csv, controls_vs_cnn.png, report.md

Run from the repository root:
    python scripts/experiment_3/04_feature_controls.py
    python scripts/experiment_3/04_feature_controls.py --tasks penta --lengths 200
    python scripts/experiment_3/04_feature_controls.py --selftest
"""

import argparse
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import MaxAbsScaler, StandardScaler

warnings.filterwarnings("ignore")

# --------------------------------------------------
# Configuration
# --------------------------------------------------

DATA_DIR = "data/processed/experiment_3/ladder"
KMER_RESULTS = "analysis/experiment_3/kmer_ladder/results.csv"
CNN_RESULTS = "analysis/experiment_3/cnn/results.csv"
OUTPUT_DIR = "analysis/experiment_3/feature_controls"
RANDOM_STATE = 42
N_BOOT = 200
STRAND_K = [6, 7, 8]
FRAME_MAX_N = 4

parser = argparse.ArgumentParser()
parser.add_argument("--lengths", type=int, nargs="+", default=[200, 500])
parser.add_argument("--tasks", nargs="+", default=["tri", "tetra", "penta"])
parser.add_argument("--selftest", action="store_true")
parser.add_argument("--data-dir", default=None, help="Default data/processed/experiment_3/ladder")
parser.add_argument("--kmer-results", default=None, help="Default analysis/experiment_3/kmer_ladder/results.csv")
parser.add_argument("--cnn-results", default=None, help="Default analysis/experiment_3/cnn/results.csv")
parser.add_argument("--out-dir", default=None, help="Default analysis/experiment_3/feature_controls")
parser.add_argument("--combined", action="store_true",
                    help="Also fit one model on frame features + strand 8-mers together.")
args = parser.parse_args()

DATA_DIR = args.data_dir or DATA_DIR
KMER_RESULTS = args.kmer_results or KMER_RESULTS
CNN_RESULTS = args.cnn_results or CNN_RESULTS
OUTPUT_DIR = args.out_dir or OUTPUT_DIR
rng = np.random.default_rng(RANDOM_STATE)
COLORS = {"c1": "#2a78d6", "c2": "#eb6834", "c3": "#1baf7a", "c4": "#eda100", "c5": "#e87ba4"}
INK, INK2, MUTED, GRID, AXIS, SURFACE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"


# --------------------------------------------------
# Features
# --------------------------------------------------

LUT = np.full(256, 255, dtype=np.uint8)
for i, ch in enumerate(b"ACGT"):
    LUT[ch] = i


def encode(seqs):
    arr = np.frombuffer("".join(seqs).encode(), dtype=np.uint8)
    codes = LUT[arr].reshape(len(seqs), -1)
    if (codes == 255).any():
        raise ValueError("Non-ACGT symbol in input.")
    return codes


def kmer_index(codes, k):
    n, L = codes.shape
    m = L - k + 1
    idx = np.zeros((n, m), dtype=np.int64)
    for j in range(k):
        idx += codes[:, j:j + m].astype(np.int64) * 4 ** (k - 1 - j)
    return idx


def strand_kmer_sparse(codes, k):
    """Strand-specific k-mer frequencies as a sparse CSR matrix (n x 4^k)."""
    idx = kmer_index(codes, k)
    n, m = idx.shape
    rows = np.repeat(np.arange(n), m)
    X = sparse.csr_matrix((np.full(rows.size, 1.0 / m, dtype=np.float32), (rows, idx.ravel())),
                          shape=(n, 4 ** k))
    X.sum_duplicates()
    return X


def frame_features(codes, max_n=FRAME_MAX_N):
    """For n = 1..max_n: n-mer frequencies at start positions 0,1,2 mod 3,
    sorted across the three phases (reading-frame invariant)."""
    blocks = []
    n_rows = codes.shape[0]
    for n in range(1, max_n + 1):
        idx = kmer_index(codes, n)
        m = idx.shape[1]
        per_phase = []
        for p in range(3):
            sub = idx[:, p::3]
            rows = np.repeat(np.arange(n_rows), sub.shape[1])
            c = np.bincount(rows * 4 ** n + sub.ravel(),
                            minlength=n_rows * 4 ** n).reshape(n_rows, 4 ** n)
            per_phase.append(c / sub.shape[1])
        stack = np.stack(per_phase, axis=2)            # n x 4^n x 3
        blocks.append(-np.sort(-stack, axis=2).reshape(n_rows, -1))
    return np.hstack(blocks).astype(np.float32)


def selftest():
    """Frame features must separate codon-structured sequence from its k-let shuffle;
    they must NOT separate an i.i.d. sequence from its mono shuffle."""
    sys.argv_backup = sys.argv
    sys.argv = ["x", "--selftest"]
    src = open(os.path.join(os.path.dirname(__file__), "01_build_shuffle_dataset.py")).read()
    ns = {}
    exec(src.split("\nselftest()\nif args")[0], ns)
    sys.argv = sys.argv_backup
    t = np.random.default_rng(1)
    codons = ["".join(c) for c in t.choice(list("ACGT"), size=(64, 3))]
    p = t.dirichlet([0.2] * 64)

    def coding(L):
        s = "".join(t.choice(codons, size=L // 3 + 2, p=p))
        off = int(t.integers(3))
        return s[off:off + L]

    def iid(L):
        return "".join(t.choice(list("ACGT"), size=L))

    for gen, shuffle_k, expect_signal in [(coding, 3, True), (iid, 1, False)]:
        real = [gen(300) for _ in range(800)]
        shuf = [ns["klet_shuffle"](s, shuffle_k, t) for s in real]
        X = frame_features(encode(real + shuf))
        y = np.r_[np.ones(800), np.zeros(800)]
        tr = np.r_[np.arange(600), 800 + np.arange(600)]
        te = np.setdiff1d(np.arange(1600), tr)
        mdl = Pipeline([("s", StandardScaler()), ("c", LogisticRegression(max_iter=2000))]).fit(X[tr], y[tr])
        auc = roc_auc_score(y[te], mdl.predict_proba(X[te])[:, 1])
        print(f"  selftest {gen.__name__} vs {shuffle_k}-let shuffle: frame-feature AUC {auc:.3f}")
        assert (auc > 0.8) if expect_signal else (abs(auc - 0.5) < 0.08), "frame-feature selftest failed"
    print("Selftest passed.")


if args.selftest:
    selftest()
    sys.exit(0)


# --------------------------------------------------
# Evaluation
# --------------------------------------------------

def genome_bootstrap_auc(y, s, genomes):
    uniq = np.unique(genomes)
    pos = {g: np.where(genomes == g)[0] for g in uniq}
    vals = []
    for _ in range(N_BOOT):
        ix = np.concatenate([pos[g] for g in rng.choice(uniq, size=len(uniq), replace=True)])
        if len(np.unique(y[ix])) == 2:
            vals.append(roc_auc_score(y[ix], s[ix]))
    return np.percentile(vals, [2.5, 97.5])


def fit_eval(X, y, tr, te, g, is_sparse):
    if is_sparse:
        model = Pipeline([("s", MaxAbsScaler()),
                          ("c", LogisticRegression(solver="liblinear", C=1.0, max_iter=2000))])
    else:
        model = Pipeline([("s", StandardScaler()),
                          ("c", LogisticRegression(max_iter=3000, C=1.0))])
    model.fit(X[tr], y[tr])
    s = model.predict_proba(X[te])[:, 1]
    lo, hi = genome_bootstrap_auc(y[te], s, g[te])
    return roc_auc_score(y[te], s), lo, hi


# --------------------------------------------------
# Run
# --------------------------------------------------

os.makedirs(OUTPUT_DIR, exist_ok=True)
rows = []
for L in args.lengths:
    path = os.path.join(DATA_DIR, f"windows_L{L}.tsv.gz")
    if not os.path.exists(path):
        print(f"Skipping L={L}: {path} not found.")
        continue
    df = pd.read_csv(path, sep="\t", usecols=["sample_id", "split", "kind", "seq"])
    codes_all = encode(df["seq"].tolist())
    df = df.drop(columns="seq")
    print(f"\n=== L={L}: {len(df)} sequences", flush=True)

    t0 = time.time()
    feats = {f"strand {k}-mer": strand_kmer_sparse(codes_all, k) for k in STRAND_K}
    feats[f"frame n<={FRAME_MAX_N}"] = frame_features(codes_all)
    if args.combined:
        feats["frame + strand 8-mer"] = sparse.hstack(
            [sparse.csr_matrix(feats[f"frame n<={FRAME_MAX_N}"]), feats["strand 8-mer"]], format="csr")
    print(f"  features built in {time.time() - t0:.0f}s "
          + ", ".join(f"{n}: {X.shape[1]}" for n, X in feats.items()), flush=True)

    for task in args.tasks:
        sel = df["kind"].isin(["real", task]).to_numpy()
        if not (df.loc[sel, "kind"] == task).any():
            continue
        y = (df.loc[sel, "kind"] == "real").to_numpy().astype(int)
        split = df.loc[sel, "split"].to_numpy()
        g = df.loc[sel, "sample_id"].to_numpy()
        tr, te = split == "train", split == "test"
        for name, X in feats.items():
            t1 = time.time()
            Xs = X[sel] if sparse.issparse(X) else X[sel]
            auc, lo, hi = fit_eval(Xs, y, tr, te, g, sparse.issparse(X))
            rows.append({"length": L, "task": f"real_vs_{task}", "features": name,
                         "n_features": X.shape[1], "test_auc": auc, "ci_low": lo, "ci_high": hi})
            print(f"  L={L} real vs {task:5s} {name:14s}: AUC {auc:.3f} [{lo:.3f}, {hi:.3f}] "
                  f"({time.time() - t1:.0f}s)", flush=True)

res = pd.DataFrame(rows)

# add references from steps 02 and 03
ref = []
if os.path.exists(KMER_RESULTS):
    k = pd.read_csv(KMER_RESULTS)
    k = k[(k.model == "LR") & (k.k == 6) & k.length.isin(res.length) & k.task.isin(res.task)]
    ref.append(k.assign(features="canonical 6-mer")[["length", "task", "features", "n_features",
                                                      "test_auc", "auc_ci_low", "auc_ci_high"]]
               .rename(columns={"auc_ci_low": "ci_low", "auc_ci_high": "ci_high"}))
if os.path.exists(CNN_RESULTS):
    c = pd.read_csv(CNN_RESULTS)
    c = c[c.length.isin(res.length) & c.task.isin(res.task)]
    ref.append(c.assign(features="CNN", n_features=np.nan)[["length", "task", "features", "n_features",
                                                             "cnn_test_auc", "cnn_ci_low", "cnn_ci_high"]]
               .rename(columns={"cnn_test_auc": "test_auc", "cnn_ci_low": "ci_low",
                                "cnn_ci_high": "ci_high"}))
allres = pd.concat([res] + ref, ignore_index=True)
allres.to_csv(os.path.join(OUTPUT_DIR, "results.csv"), index=False)

FEATURE_ORDER = ["canonical 6-mer", "strand 6-mer", "strand 7-mer", "strand 8-mer",
                 f"frame n<={FRAME_MAX_N}", "frame + strand 8-mer", "CNN"]
pivot = (allres.pivot_table(index=["length", "task"], columns="features", values="test_auc")
         .reindex(columns=[f for f in FEATURE_ORDER if f in allres.features.unique()])
         .reset_index())


# --------------------------------------------------
# Figure
# --------------------------------------------------

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    order = {"real_vs_tri": 3, "real_vs_tetra": 4, "real_vs_penta": 5}
    series = [("canonical 6-mer", COLORS["c1"], "o"), ("strand 8-mer", COLORS["c4"], "D"),
              (f"frame n<={FRAME_MAX_N}", COLORS["c3"], "^")]
    if "frame + strand 8-mer" in set(allres.features):
        series.append(("frame + strand 8-mer", COLORS["c5"], "P"))
    series.append(("CNN", COLORS["c2"], "s"))
    lengths = sorted(allres.length.unique())
    fig, axes = plt.subplots(1, len(lengths), figsize=(5.5 * len(lengths), 4.2), sharey=True,
                             facecolor=SURFACE, squeeze=False)
    for ax, L in zip(axes[0], lengths):
        d = allres[allres.length == L]
        tasks = sorted(d.task.unique(), key=lambda t: order.get(t, 9))
        x = np.arange(len(tasks))
        ax.set_facecolor(SURFACE)
        for side in ["top", "right"]:
            ax.spines[side].set_visible(False)
        for side in ["left", "bottom"]:
            ax.spines[side].set_color(AXIS)
        ax.tick_params(colors=MUTED, labelcolor=INK2, labelsize=9)
        ax.grid(True, axis="y", color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.axhline(0.5, color=AXIS, linewidth=1, linestyle="--")
        offsets = np.linspace(-0.27, 0.27, len(series))
        for (name, col, mk), off in zip(series, offsets):
            v = [d[(d.task == t) & (d.features == name)]["test_auc"] for t in tasks]
            v = [float(a.iloc[0]) if len(a) else np.nan for a in v]
            ax.plot(x + off, v, linestyle="none", marker=mk, markersize=9, color=col,
                    markeredgecolor=SURFACE, markeredgewidth=2, label=name)
        ax.set_xticks(x)
        ax.set_xticklabels([t.replace("real_vs_", "real vs ") for t in tasks])
        ax.set_xlim(-0.5, len(tasks) - 0.5)
        ax.set_ylim(0.4, 1.02)
        ax.set_title(f"{L} bp windows", color=INK, fontsize=11, loc="left")
    axes[0][0].set_ylabel("Test ROC-AUC (20 held-out genomes)", color=INK2)
    h, l = axes[0][0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=9, labelcolor=INK2, loc="lower center", ncol=len(series))
    fig.suptitle("What carries the order the CNN finds: longer words, or reading-frame periodicity?",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.07, 1, 0.93))
    fig.savefig(os.path.join(OUTPUT_DIR, "controls_vs_cnn.png"), dpi=150, facecolor=SURFACE)
    plt.close(fig)
except ImportError:
    print("matplotlib not available; skipping figure.")


def md(frame):
    cols = [str(c) for c in frame.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in frame.iterrows():
        out.append("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r) + " |")
    return "\n".join(out)


with open(os.path.join(OUTPUT_DIR, "report.md"), "w") as fh:
    fh.write("\n".join([
        "# Experiment 3 — Step 04: feature controls vs CNN", "",
        "H1 longer / strand-specific words: strand k-mer LR, k = 6, 7, 8.",
        f"H2 reading-frame periodicity: frame features (n-mers n<={FRAME_MAX_N} by codon phase, sorted).", "",
        "## Test ROC-AUC", "", md(pivot), "", "Figure: `controls_vs_cnn.png`.", "",
    ]))

pd.set_option("display.width", 180)
print("\n=== TEST ROC-AUC ===")
print(pivot.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print(f"\nOutputs written to {OUTPUT_DIR}/")
