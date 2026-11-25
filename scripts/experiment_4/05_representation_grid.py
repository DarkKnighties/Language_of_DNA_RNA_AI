"""
Experiment 4 - Step 05: which representation, which model? (brief Tasks 3 and 4)
================================================================================

Question
    The brief asks for Bag-of-Words, TF-IDF and embedding representations, simple
    models (logistic regression, decision trees) and more advanced ones, and how
    performance changes with the representation. Every combination is scored on
    both tasks of this project:

    disease  HP vs NHP genomes. Scored four ways, because Experiment 2 showed the
             naive score is lab + lineage confounding:
               S1 random genome folds (Experiment 1's folds)      - the naive number
               S2 whole BioProjects held out
               S3 phylogroup held out AND same-project genomes removed from training
                  (Experiment 2's G4 scheme: lab and lineage held out together)
               S4 the 20 held-out test genomes (Experiment 1 split)
             S1, S2, S3 are cross-validation over the 80 training genomes.
    shuffle  real vs 4-let / 5-let shuffled 200 bp windows (Experiment 3 ladder):
             train 80 genomes, test 20 genomes.

Representations ("documents" = windows)
    bow_kK         Bag-of-Words: canonical k-mer counts (CountVectorizer analogue)
    tfidf_kK       TF-IDF of the same counts (IDF learned on training windows only)
    w2v_kK         mean word2vec vector of every overlapping k-mer (step 03 genome-text vectors)
    w2v_tfidf_k6   TF-IDF-weighted mean word2vec vector
    noise_k0       30 random numbers per window: the no-signal control
Models (fixed hyper-parameters)
    LR    scaled logistic regression (C = 1)
    Tree  decision tree (max depth 8, min 20 windows per leaf)
    RF    random forest (200 trees, min 5 per leaf; skipped above 5,000 features)
    MLP   one hidden layer of 128 units, early stopping on 10% of training windows
A window's score is P(class); a genome's score (disease task) is the mean of its window scores.

Class balance (disease task, added after the first run)
    Every project holds one class only, so cross-validation folds differ a lot in their HP:NHP
    mix. A model trained on an HP-heavy fold scores everything higher; pooling scores across
    folds then gives AUCs far BELOW 0.5 even for features with no signal at all (simulated:
    pure-noise features give 0.18 with projects held out, 0.42 with lab + lineage held out -
    exactly the values the first run produced). Training genomes are therefore balanced per
    fold (majority class subsampled), and a `noise_k0` control (30 random features) is scored
    in every scheme so the table shows each scheme's floor. --no-balance reproduces the first run.
    Re-running only --tasks disease keeps the earlier shuffle rows in results.csv.

Inputs
    data/processed/experiment_4/windows_L1000.tsv.gz, w2v_genome_k*.kv      (steps 01, 03)
    data/processed/experiment_3/ladder/windows_L200.tsv.gz                  (Experiment 3)
    data/metadata/ecoli/experiment_1/cv_folds.csv                           (S1 folds)
    analysis/experiment_2/lineage/lineage_table.csv                         (projects, phylogroups)
    analysis/experiment_3/cnn/results.csv, analysis/experiment_4/transformer/results.csv (references, optional)

Outputs (analysis/experiment_4/representation_grid/)
    results.csv, disease_grid.png, shuffle_grid.png, report.md

Run from the repository root:
    python scripts/experiment_4/05_representation_grid.py
    python scripts/experiment_4/05_representation_grid.py --tasks disease --models LR Tree      # quick
    python scripts/experiment_4/05_representation_grid.py --null-only     # noise null + redraw (~5 min)
Runtime: ~30-60 min on CPU with all models (RF dominates; use --models LR Tree MLP to halve it).
"""

import argparse
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd
from scipy import sparse as sp
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_extraction.text import TfidfTransformer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import MaxAbsScaler, StandardScaler
from sklearn.tree import DecisionTreeClassifier

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lang_common import (ANALYSIS_DIR, CORPUS_DIR, EXP3_CNN_DIR, INK, INK2, LADDER_DIR, RANDOM_STATE,  # noqa: E402
                         SURFACE, bootstrap_auc_ci, encode, get_plt, kmer_index, load_genome_table, md_table,
                         window_kmer_matrix)

warnings.filterwarnings("ignore")

ALL_REPS = ["noise_k0", "bow_k3", "tfidf_k3", "bow_k6", "tfidf_k6", "tfidf_k8", "w2v_k3", "w2v_k4", "w2v_k6", "w2v_tfidf_k6"]
ALL_MODELS = ["LR", "Tree", "RF", "MLP"]

parser = argparse.ArgumentParser()
parser.add_argument("--tasks", nargs="+", default=["disease", "shuffle"])
parser.add_argument("--reps", nargs="+", default=ALL_REPS)
parser.add_argument("--models", nargs="+", default=ALL_MODELS)
parser.add_argument("--disease-windows", type=int, default=100, help="1 kb windows per genome used (disease).")
parser.add_argument("--shuffle-tasks", nargs="+", default=["tetra", "penta"])
parser.add_argument("--shuffle-length", type=int, default=200)
parser.add_argument("--shuffle-cap", type=int, default=15000, help="Training windows per class (shuffle task).")
parser.add_argument("--jobs", type=int, default=-1)
parser.add_argument("--null-reps", type=int, default=200,
                    help="Disease task: repetitions of the pure-noise null per scheme (0 = skip).")
parser.add_argument("--null-only", action="store_true",
                    help="Only (re)compute the disease null and redraw the report from the saved results.csv.")
parser.add_argument("--no-balance", action="store_true",
                    help="Disease task: do NOT balance HP/NHP training genomes per fold (reproduces the first run).")
parser.add_argument("--out-dir", default=os.path.join(ANALYSIS_DIR, "representation_grid"))
args = parser.parse_args()
os.makedirs(args.out_dir, exist_ok=True)
plt = get_plt()
rng = np.random.default_rng(RANDOM_STATE)


# --------------------------------------------------
# Representations
# --------------------------------------------------

_w2v_cache = {}


def w2v_matrix(k):
    """4^k x d matrix of word vectors indexed by strand-specific k-mer code (zeros for unseen words)."""
    if k in _w2v_cache:
        return _w2v_cache[k]
    from gensim.models import KeyedVectors
    p = os.path.join(CORPUS_DIR, f"w2v_genome_k{k}.kv")
    if not os.path.exists(p):
        return None
    kv = KeyedVectors.load(p)
    E = np.zeros((4 ** k, kv.vector_size), dtype=np.float32)
    for w in kv.index_to_key:
        E[kmer_index(w)] = kv[w]
    _w2v_cache[k] = E
    return E


class Rep:
    """Builds the raw matrix once; fit/transform handles anything learned (TF-IDF weights) on training rows."""

    def __init__(self, name, codes):
        self.name = name
        kind, k = name.rsplit("_k", 1)
        self.kind, self.k = kind, int(k)
        if kind == "noise":
            # signal-free control: 30 random features per window. Its AUC is the floor each
            # evaluation scheme produces by itself (see the class-balance note in the docstring).
            self.X = np.random.default_rng(RANDOM_STATE).normal(size=(len(codes), 30)).astype(np.float32)
            self.E, self.n_features = None, 30
            return
        canonical = kind in ("bow", "tfidf")
        self.X, _ = window_kmer_matrix(codes, self.k, canonical=canonical, sparse=True)
        self.X = self.X.tocsr()
        self.E = w2v_matrix(self.k) if kind.startswith("w2v") else None
        if kind.startswith("w2v") and self.E is None:
            raise FileNotFoundError(f"w2v_genome_k{self.k}.kv missing (run step 03)")
        self.n_features = self.X.shape[1] if self.E is None else self.E.shape[1]

    def fit_transform(self, tr, te):
        Xtr, Xte = self.X[tr], self.X[te]
        if self.kind in ("bow", "noise"):
            return Xtr, Xte
        if self.kind in ("tfidf", "w2v_tfidf"):
            t = TfidfTransformer().fit(Xtr)
            Xtr, Xte = t.transform(Xtr), t.transform(Xte)
            if self.kind == "tfidf":
                return Xtr, Xte
        out = []
        for M in (Xtr, Xte):
            w = np.asarray(M.sum(axis=1)).ravel()
            out.append(np.asarray(M @ self.E) / np.maximum(w, 1e-12)[:, None])
        return out[0], out[1]


def make_model(name, n_features, is_sparse):
    scaler = MaxAbsScaler() if is_sparse else StandardScaler()
    if name == "LR":
        return make_pipeline(scaler, LogisticRegression(C=1.0, max_iter=3000))
    if name == "Tree":
        return DecisionTreeClassifier(max_depth=8, min_samples_leaf=20, random_state=RANDOM_STATE)
    if name == "RF":
        if n_features > 5000:
            return None
        return RandomForestClassifier(n_estimators=200, min_samples_leaf=5, n_jobs=args.jobs, random_state=RANDOM_STATE)
    if name == "MLP":
        return make_pipeline(scaler, MLPClassifier(hidden_layer_sizes=(128,), early_stopping=True, max_iter=200,
                                                   random_state=RANDOM_STATE))
    raise ValueError(name)


def fit_predict(rep, model_name, tr, te, y):
    Xtr, Xte = rep.fit_transform(tr, te)
    m = make_model(model_name, rep.n_features, sp.issparse(Xtr))
    if m is None:
        return None
    m.fit(Xtr, y[tr])
    return m.predict_proba(Xte)[:, 1]


results = []
prev_keep = None
_prev = os.path.join(args.out_dir, "results.csv")
if os.path.exists(_prev):
    _p = pd.read_csv(_prev)
    _rerun = _p["task"].eq("disease") if "disease" in args.tasks else pd.Series(False, index=_p.index)
    if args.null_only:
        _rerun[:] = False
    elif "shuffle" in args.tasks:
        _rerun |= _p["task"].str.startswith("real_vs")
    prev_keep = _p[~_rerun]
    if len(prev_keep):
        print(f"Keeping {len(prev_keep)} earlier result rows for tasks not re-run.", flush=True)


def save_partial():
    out = pd.DataFrame(results)
    if prev_keep is not None and len(prev_keep):
        out = pd.concat([out, prev_keep], ignore_index=True)
    out.to_csv(os.path.join(args.out_dir, "results.csv"), index=False)


# --------------------------------------------------
# Disease task
# --------------------------------------------------

null = None
if "disease" in args.tasks or args.null_only:
    print("=== Disease task (HP vs NHP) ===", flush=True)
    path = os.path.join(CORPUS_DIR, "windows_L1000.tsv.gz")
    if not os.path.exists(path):
        sys.exit(f"ERROR: {path} not found (step 01).")
    w = pd.read_csv(path, sep="\t", usecols=["sample_id"] if args.null_only else ["sample_id", "seq"])
    w = (w.sample(frac=1.0, random_state=RANDOM_STATE).groupby("sample_id").head(args.disease_windows)
         .sort_values("sample_id", kind="stable").reset_index(drop=True))
    g = load_genome_table().set_index("sample_id")
    w = w[w["sample_id"].isin(g.index)].reset_index(drop=True)
    gid = w["sample_id"].to_numpy()
    y = (g.loc[gid, "label"].to_numpy() == "HP").astype(int)
    split = g.loc[gid, "split"].to_numpy()
    codes = None if args.null_only else encode(w["seq"].tolist())
    del w

    gtr = g[g["split"] == "train"]
    folds_path = "data/metadata/ecoli/experiment_1/cv_folds.csv"
    if os.path.exists(folds_path):
        f1 = pd.read_csv(folds_path).set_index("sample_id")["cv_fold"]
    else:
        print("  cv_folds.csv not found: S1 uses random genome folds", flush=True)
        f1 = pd.Series(rng.integers(0, 5, len(gtr)), index=gtr.index)
    gkf = GroupKFold(n_splits=min(5, gtr["project"].nunique()))
    f2 = pd.Series(-1, index=gtr.index)
    for i, (_, te) in enumerate(gkf.split(gtr, groups=gtr["project"])):
        f2.iloc[te] = i
    schemes = {"S1 random genome folds": f1, "S2 projects held out": f2,
               "S3 lab + lineage held out": gtr["phylogroup"]}

    def balance(train_g, fold_key):
        """Equal numbers of HP and NHP training genomes (majority class subsampled, fixed seed per fold).
        Without this, folds whose training set is HP-heavy score their test genomes higher, and pooling
        those scores across folds produces AUCs far BELOW 0.5 even for pure-noise features."""
        if args.no_balance:
            return train_g
        tg = sorted(train_g)
        lab = g.loc[tg, "label"].to_numpy()
        hp, nhp = [x for x, l in zip(tg, lab) if l == "HP"], [x for x, l in zip(tg, lab) if l != "HP"]
        n = min(len(hp), len(nhp))
        if n == 0:
            return train_g
        r = np.random.default_rng(RANDOM_STATE + sum(ord(c) for c in str(fold_key)))
        return set(r.choice(hp, n, replace=False)) | set(r.choice(nhp, n, replace=False))

    def genome_scores(score, rows):
        d = pd.DataFrame({"g": gid[rows], "s": score}).groupby("g")["s"].mean()
        return d.index.to_numpy(), d.to_numpy()

    def run_null(reps):
        """Pure-noise features, same folds, balancing and genome scoring: the AUC each scheme gives by chance.
        With one class per project, genome scores within a fold share an offset and folds differ in class mix,
        so pooled AUCs spread widely even with no signal; a single noise draw is not enough to judge that."""
        rows = []
        nrng = np.random.default_rng(RANDOM_STATE + 7)
        for b in range(reps):
            Xn = nrng.normal(size=(len(gid), 30)).astype(np.float32)
            plan = [(sname, folds) for sname, folds in schemes.items()] + [("S4 held-out test genomes", None)]
            for sname, folds in plan:
                gs, gsc = [], []
                if folds is None:
                    fold_list = [(balance(set(gtr.index), "S4"), set(g.index[g["split"] == "test"]))]
                else:
                    fold_list = []
                    for f in sorted(folds.unique()):
                        test_g = set(folds.index[folds == f])
                        train_g = set(folds.index[folds != f])
                        if sname.startswith("S3"):
                            tp = set(g.loc[list(test_g), "project"])
                            train_g = {x for x in train_g if g.loc[x, "project"] not in tp}
                        fold_list.append((balance(train_g, f), test_g))
                for train_g, test_g in fold_list:
                    tr = np.where(np.isin(gid, list(train_g)))[0]
                    te = np.where(np.isin(gid, list(test_g)))[0]
                    if len(np.unique(y[tr])) < 2 or len(te) == 0:
                        continue
                    m = make_model("LR", 30, False).fit(Xn[tr], y[tr])
                    gg, ss = genome_scores(m.predict_proba(Xn[te])[:, 1], te)
                    gs += list(gg)
                    gsc += list(ss)
                yg = (g.loc[gs, "label"].to_numpy() == "HP").astype(int)
                rows.append({"scheme": sname, "rep": b, "auc": roc_auc_score(yg, gsc)})
            if (b + 1) % 50 == 0:
                print(f"  null: {b + 1}/{reps} repetitions", flush=True)
        return pd.DataFrame(rows)

    if args.null_reps > 0:
        print(f"Computing the noise null ({args.null_reps} repetitions per scheme) ...", flush=True)
        null = run_null(args.null_reps)
        null.to_csv(os.path.join(args.out_dir, "null.csv"), index=False)

    for rname in ([] if args.null_only else args.reps):
        try:
            rep = Rep(rname, codes)
        except FileNotFoundError as e:
            print(f"  {rname}: {e}; skipped")
            continue
        for mname in args.models:
            for sname, folds in schemes.items():
                t0 = time.time()
                oof_g, oof_s = [], []
                n_folds = 0
                for f in sorted(folds.unique()):
                    test_g = set(folds.index[folds == f])
                    train_g = set(folds.index[folds != f])
                    if sname.startswith("S3"):
                        test_proj = set(g.loc[list(test_g), "project"])
                        train_g = {x for x in train_g if g.loc[x, "project"] not in test_proj}
                    train_g = balance(train_g, f)
                    tr = np.where(np.isin(gid, list(train_g)))[0]
                    te = np.where(np.isin(gid, list(test_g)))[0]
                    if len(np.unique(y[tr])) < 2 or len(te) == 0:
                        continue
                    s = fit_predict(rep, mname, tr, te, y)
                    if s is None:
                        break
                    gg, ss = genome_scores(s, te)
                    oof_g += list(gg)
                    oof_s += list(ss)
                    n_folds += 1
                if not oof_s:
                    continue
                yg = (g.loc[oof_g, "label"].to_numpy() == "HP").astype(int)
                auc = roc_auc_score(yg, oof_s)
                lo, hi = bootstrap_auc_ci(yg, np.array(oof_s), np.array(oof_g), rng)
                results.append({"task": "disease", "scheme": sname, "representation": rname, "model": mname,
                                "auc": auc, "ci_low": lo, "ci_high": hi, "genomes": len(oof_g), "folds": n_folds,
                                "n_features": rep.n_features, "seconds": time.time() - t0})
                print(f"  {rname:13s} {mname:4s} {sname:26s} AUC {auc:.3f} [{lo:.2f}, {hi:.2f}] "
                      f"({time.time() - t0:.0f}s)", flush=True)
            # S4: train on 80 training genomes, score the 20 test genomes
            t0 = time.time()
            train_g = balance(set(gtr.index), "S4")
            tr, te = np.where(np.isin(gid, list(train_g)))[0], np.where(split == "test")[0]
            s = fit_predict(rep, mname, tr, te, y)
            if s is not None:
                gg, ss = genome_scores(s, te)
                yg = (g.loc[gg, "label"].to_numpy() == "HP").astype(int)
                auc = roc_auc_score(yg, ss)
                lo, hi = bootstrap_auc_ci(yg, ss, gg, rng)
                results.append({"task": "disease", "scheme": "S4 held-out test genomes", "representation": rname,
                                "model": mname, "auc": auc, "ci_low": lo, "ci_high": hi, "genomes": len(gg), "folds": 1,
                                "n_features": rep.n_features, "seconds": time.time() - t0})
                print(f"  {rname:13s} {mname:4s} {'S4 held-out test genomes':26s} AUC {auc:.3f}", flush=True)
        save_partial()
    del codes


# --------------------------------------------------
# Real vs shuffled task
# --------------------------------------------------

if "shuffle" in args.tasks and not args.null_only:
    L = args.shuffle_length
    path = os.path.join(LADDER_DIR, f"windows_L{L}.tsv.gz")
    if not os.path.exists(path):
        print(f"Skipping shuffle task: {path} not found.")
    else:
        print(f"\n=== Real vs shuffled ({L} bp) ===", flush=True)
        df = pd.read_csv(path, sep="\t", usecols=["sample_id", "split", "kind", "seq"])
        for task in args.shuffle_tasks:
            d = df[df["kind"].isin(["real", task])].reset_index(drop=True)
            if not (d["kind"] == task).any():
                continue
            y = (d["kind"] == "real").to_numpy().astype(int)
            tr_all = np.where(d["split"] == "train")[0]
            te = np.where(d["split"] == "test")[0]
            tr = np.concatenate([rng.choice(tr_all[y[tr_all] == c], size=min(args.shuffle_cap, (y[tr_all] == c).sum()),
                                            replace=False) for c in (0, 1)])
            codes = encode(d["seq"].tolist())
            gte = d["sample_id"].to_numpy()[te]
            for rname in args.reps:
                try:
                    rep = Rep(rname, codes)
                except FileNotFoundError as e:
                    print(f"  {rname}: {e}; skipped")
                    continue
                for mname in args.models:
                    t0 = time.time()
                    s = fit_predict(rep, mname, tr, te, y)
                    if s is None:
                        continue
                    auc = roc_auc_score(y[te], s)
                    lo, hi = bootstrap_auc_ci(y[te], s, gte, rng)
                    results.append({"task": f"real_vs_{task}", "scheme": f"test genomes, {L} bp", "representation": rname,
                                    "model": mname, "auc": auc, "ci_low": lo, "ci_high": hi, "genomes": len(set(gte)),
                                    "folds": 1, "n_features": rep.n_features, "seconds": time.time() - t0})
                    print(f"  {task:6s} {rname:13s} {mname:4s} AUC {auc:.3f} [{lo:.3f}, {hi:.3f}] ({time.time() - t0:.0f}s)",
                          flush=True)
                save_partial()

if null is None and os.path.exists(os.path.join(args.out_dir, "null.csv")):
    null = pd.read_csv(os.path.join(args.out_dir, "null.csv"))
null_sum = None
if null is not None and len(null):
    null_sum = null.groupby("scheme")["auc"].agg(
        noise_mean="mean", noise_95pct=lambda v: float(np.percentile(v, 95)),
        noise_99pct=lambda v: float(np.percentile(v, 99))).reset_index()

res = pd.DataFrame(results)
# keep earlier rows for tasks not re-run this time (e.g. --tasks disease keeps the shuffle results)
if prev_keep is not None and len(prev_keep):
    res = pd.concat([res, prev_keep], ignore_index=True)
res.to_csv(os.path.join(args.out_dir, "results.csv"), index=False)
if res.empty:
    sys.exit("No results.")


# --------------------------------------------------
# References (CNN, transformer)
# --------------------------------------------------

refs = []
p = os.path.join(EXP3_CNN_DIR, "results.csv")
if os.path.exists(p):
    c = pd.read_csv(p)
    c = c[c["length"] == args.shuffle_length]
    refs += [{"task": r["task"], "model": "CNN (Exp 3)", "auc": r["cnn_test_auc"]} for _, r in c.iterrows()]
p = os.path.join(ANALYSIS_DIR, "transformer", "results.csv")
if os.path.exists(p):
    t = pd.read_csv(p)
    t = t[t["length"] == args.shuffle_length]
    refs += [{"task": r["task"], "model": r["model"].replace("_", " "), "auc": r["test_auc"]} for _, r in t.iterrows()]
refs = pd.DataFrame(refs)


# --------------------------------------------------
# Figures
# --------------------------------------------------

def heat(ax, d, title, vmin=0.3, vmax=1.0, mark_above=None):
    piv = d.pivot_table(index="representation", columns="model", values="auc")
    piv = piv.reindex([r for r in ALL_REPS if r in piv.index])[[m for m in ALL_MODELS if m in piv.columns]]
    im = ax.imshow(piv.to_numpy(), cmap="RdBu_r", vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_xticks(range(piv.shape[1]))
    ax.set_xticklabels(piv.columns, color=INK2, fontsize=9)
    ax.set_yticks(range(piv.shape[0]))
    ax.set_yticklabels(piv.index, color=INK2, fontsize=9)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = piv.iat[i, j]
            if not np.isnan(v):
                star = "*" if mark_above is not None and v > mark_above else ""
                ax.text(j, i, f"{v:.2f}{star}", ha="center", va="center", fontsize=8,
                        fontweight="bold" if star else "normal",
                        color="white" if abs(v - 0.65) > 0.25 else INK)
    ax.set_title(title, color=INK, fontsize=9, loc="left")
    for s in ax.spines.values():
        s.set_visible(False)
    return im


dis = res[res["task"] == "disease"]
if len(dis):
    schemes = [s for s in ["S1 random genome folds", "S2 projects held out", "S3 lab + lineage held out",
                           "S4 held-out test genomes"] if s in set(dis["scheme"])]
    fig, axes = plt.subplots(1, len(schemes), figsize=(3.6 * len(schemes), 4.4), facecolor=SURFACE, squeeze=False)
    for ax, s in zip(axes[0], schemes):
        thr = None
        title = s
        if null_sum is not None and s in set(null_sum["scheme"]):
            thr = float(null_sum.loc[null_sum["scheme"] == s, "noise_95pct"].iloc[0])
            title = f"{s}\nnoise 95th percentile {thr:.2f} (* = above)"
        im = heat(ax, dis[dis["scheme"] == s], title, mark_above=thr)
    for ax in axes[0][1:]:
        ax.set_yticklabels([])
    fig.colorbar(im, ax=axes[0].tolist(), shrink=0.8).set_label("Genome-level ROC-AUC (0.5 = chance)", color=INK2, fontsize=8)
    fig.suptitle("HP vs NHP: every representation and model, graded four ways", color=INK, fontsize=11, x=0.01, y=1.07, ha="left")
    fig.savefig(os.path.join(args.out_dir, "disease_grid.png"), dpi=150, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)

shf = res[res["task"].str.startswith("real_vs")]
if len(shf):
    tasks = sorted(shf["task"].unique())
    fig, axes = plt.subplots(1, len(tasks), figsize=(4.2 * len(tasks), 4.4), facecolor=SURFACE, squeeze=False)
    for ax, t in zip(axes[0], tasks):
        title = t.replace("real_vs_", "real vs ") + f" ({args.shuffle_length} bp)"
        if len(refs):
            r = refs[refs["task"] == t]
            if len(r):
                title += "\n" + ", ".join(f"{m} {a:.2f}" for m, a in zip(r["model"], r["auc"]))
        im = heat(ax, shf[shf["task"] == t], title, vmin=0.3, vmax=1.0)
    fig.colorbar(im, ax=axes[0].tolist(), shrink=0.8).set_label("Test ROC-AUC", color=INK2, fontsize=8)
    fig.suptitle("Real vs shuffled DNA: representation x model", color=INK, fontsize=11, x=0.01, y=1.07, ha="left")
    fig.savefig(os.path.join(args.out_dir, "shuffle_grid.png"), dpi=150, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------
# Report
# --------------------------------------------------

lines = ["# Experiment 4 - Step 05: representation x model grid", ""]
if len(dis):
    piv = dis.pivot_table(index=["representation", "model"], columns="scheme", values="auc").reset_index()
    best = dis.sort_values("auc", ascending=False).groupby("scheme").head(1)[["scheme", "representation", "model", "auc"]]
    lines += ["## HP vs NHP (genome-level ROC-AUC)", "",
              "S1-S3: cross-validation on the 80 training genomes; S4: 20 held-out test genomes. "
              "S3 holds out lab and lineage together (Experiment 2's decisive test).", "",
              md_table(piv), "", "Best per scheme:", "", md_table(best), ""]
    if null_sum is not None:
        above = dis.merge(null_sum, on="scheme")
        above = above[above["auc"] > above["noise_95pct"]][["scheme", "representation", "model", "auc", "noise_95pct"]]
        n_cells = dis.groupby("scheme").size().rename("cells").reset_index()
        cnt = above.groupby("scheme").size().rename("cells_above_95pct").reset_index()
        ns = null_sum.merge(n_cells, on="scheme", how="left").merge(cnt, on="scheme", how="left").fillna({"cells_above_95pct": 0})
        ns["expected_by_chance"] = 0.05 * ns["cells"]
        lines += ["### What pure noise scores in each scheme", "",
                  f"{int(null['rep'].nunique())} repetitions of 30 random features per window, same folds, "
                  "balancing and genome scoring (logistic regression). With one class per project, a "
                  "single noise draw can land far from 0.5, so a cell is only evidence if it beats the "
                  "noise 95th percentile - and about 5% of cells will by chance.", "",
                  md_table(ns), "", "Cells above the noise 95th percentile:", "",
                  md_table(above) if len(above) else "(none)", ""]
if len(shf):
    piv = shf.pivot_table(index=["representation", "model"], columns="task", values="auc").reset_index()
    lines += ["## Real vs shuffled (test ROC-AUC, 20 held-out genomes)", "", md_table(piv), ""]
    if len(refs):
        lines += ["References:", "", md_table(refs), ""]
lines += ["Figures: `disease_grid.png`, `shuffle_grid.png`.", ""]
with open(os.path.join(args.out_dir, "report.md"), "w") as fh:
    fh.write("\n".join(lines))
print(f"\nOutputs written to {args.out_dir}/")
