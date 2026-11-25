#!/usr/bin/env python3
"""
Experiment 5, step 08 - paired per-fold test, and the C sensitivity.

This replaces step 07's Null A, which was badly designed. That null
shuffled the k-mer block and asked whether the real features beat pure
noise of the same dimension. With 2,080 features over 271 genomes,
shuffled features are catastrophic (mean delta -0.136), so almost any
real feature set "clears" that null. It had no power to distinguish
weakly from strongly informative features, and it reported
"REAL - clears the dimensionality null" for an observed delta of
-0.042, i.e. for k-mers actively making the model WORSE. Discard those
verdicts.

Two things this does instead.

1. PAIRED PER-FOLD TEST. For each fold, fit metadata and metadata+k-mer
   on the same training genomes and score the same held-out genomes with
   both. The per-fold AUC difference is then a paired observation, and
   across folds and seeds a sign test and a Wilcoxon signed-rank test
   say whether the increment is consistently positive. This is the
   standard comparison and it has power.

2. C SENSITIVITY. Step 06 and 07 disagreed about the combined model
   (window-level +0.032 vs genome-level -0.042) while agreeing on the
   single-feature-set models. The likely cause is overfitting at
   C=1 with 2,080 standardised features, so the combined result is
   swept across C to see whether any conclusion is stable.

Window-level, matching Experiment 1 and step 06: windows are rows,
equal genome weight, genome score = mean window probability.

Usage:
    python scripts/experiment_5/08_paired_test.py --k 6 \\
        --max-windows-per-genome 150
    python scripts/experiment_5/08_paired_test.py --k 6 \\
        --C 0.001 0.01 0.1 1.0 --schemes st

Needs pandas, numpy, scipy, scikit-learn.
"""

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, binomtest
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

FEATURE_DIR = Path("data/processed/experiment_5/uk")
MANIFEST = Path("data/metadata/avian/avian_manifest_uk_ready.csv")
DIAGNOSTICS = Path("analysis/experiment_5/contig_diagnostics_uk.csv")

META_FEATURES = ["contig_count", "n50", "total_length",
                 "ambiguity_pct", "gc_pct", "longest_contig"]
POSITIVE = "Infection"
MIN_TEST_PER_CLASS = 5


def model(C):
    return Pipeline([
        ("scale", StandardScaler()),
        ("lr", LogisticRegression(max_iter=3000, solver="liblinear", C=C)),
    ])


def load_windows(path, cap, seed=0):
    head = pd.read_csv(path, nrows=0)
    kcols = [c for c in head.columns if c.startswith("kmer_")]
    df = pd.read_csv(path, usecols=["sample_id"] + kcols,
                     dtype={c: np.float32 for c in kcols})
    if cap is not None:
        rng = np.random.default_rng(seed)
        parts = []
        for _, g in df.groupby("sample_id", sort=False):
            idx = g.index.to_numpy()
            if len(idx) > cap:
                idx = rng.choice(idx, cap, replace=False)
            parts.append(idx)
        df = df.loc[np.sort(np.concatenate(parts))].reset_index(drop=True)
    return df["sample_id"].to_numpy(), \
        df[kcols].to_numpy(dtype=np.float32, copy=False), kcols


def fold_auc(Xw, wg, gy, weights, tr_g, te_g, C):
    """Fit on train genomes, return genome-level AUC on the test fold."""
    tr = np.isin(wg, tr_g)
    te = np.isin(wg, te_g)
    if tr.sum() == 0 or te.sum() == 0:
        return float("nan")
    ytr = gy[wg[tr]]
    if len(np.unique(ytr)) < 2:
        return float("nan")
    yte = gy[te_g]
    if min((yte == 0).sum(), (yte == 1).sum()) < MIN_TEST_PER_CLASS:
        return float("nan")
    m = model(C).fit(Xw[tr], ytr, **{"lr__sample_weight": weights[tr]})
    p = m.predict_proba(Xw[te])[:, 1]
    gi = wg[te]
    s = np.bincount(gi, weights=p, minlength=len(gy))
    n = np.bincount(gi, minlength=len(gy))
    sc = s[te_g] / np.maximum(n[te_g], 1)
    return roc_auc_score(yte, sc)


def splits_for(scheme, gy, groups, seeds):
    for seed in seeds:
        if scheme == "random":
            sp = StratifiedKFold(5, shuffle=True,
                                 random_state=seed).split(gy, gy)
        else:
            sp = StratifiedGroupKFold(5, shuffle=True, random_state=seed
                                      ).split(np.zeros(len(gy)), gy, groups)
        for f, (tr, te) in enumerate(sp):
            yield seed, f, tr, te


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=6)
    ap.add_argument("--feature-dir", type=Path, default=FEATURE_DIR)
    ap.add_argument("--manifest", type=Path, default=MANIFEST)
    ap.add_argument("--diagnostics", type=Path, default=DIAGNOSTICS)
    ap.add_argument("--max-windows-per-genome", type=int, default=150)
    ap.add_argument("--schemes", nargs="+", default=["random", "st"])
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("--C", type=float, nargs="+", default=[1.0])
    ap.add_argument("--group-table", type=Path, default=None,
                    help="CSV with sample_id and a grouping column, e.g. "
                         "analysis/experiment_5/mash/mash_clusters.csv. "
                         "Step 09 found ~55 close pairs straddling the "
                         "ST-grouped folds in every seed, so ST is not a "
                         "sufficient grouping; mash_cluster is.")
    ap.add_argument("--group-column", default="mash_cluster",
                    help="column in --group-table to group the 'st' "
                         "scheme by instead of sequence type")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    man = pd.read_csv(args.manifest)
    man = man[man["fasta_exists"]].reset_index(drop=True)
    diag = pd.read_csv(args.diagnostics)
    gt = man.merge(diag[["genome_id"] + [c for c in META_FEATURES
                                         if c in diag.columns]],
                   on="genome_id", how="left").reset_index(drop=True)
    gy = (gt["pathogenicity_label"] == POSITIVE).astype(int).to_numpy()
    print(f"{len(gt)} genomes: {int(gy.sum())} {POSITIVE}, "
          f"{int((1 - gy).sum())} other")

    if args.group_table is not None:
        gtab = pd.read_csv(args.group_table)
        if args.group_column not in gtab.columns:
            print(f"{args.group_column} not in {args.group_table}; "
                  f"columns are {list(gtab.columns)}")
            return 1
        gmap = dict(zip(gtab["sample_id"], gtab[args.group_column]))
        missing = [s for s in gt["sample_id"] if s not in gmap]
        if missing:
            print(f"  {len(missing)} genomes absent from the group table "
                  f"- each gets its own group")
        groups = np.array([str(gmap.get(s, f"solo_{i}"))
                           for i, s in enumerate(gt["sample_id"])])
        print(f"grouping by {args.group_column}: "
              f"{len(set(groups))} groups "
              f"(largest {pd.Series(groups).value_counts().iloc[0]})")
    else:
        st = pd.to_numeric(gt["st"], errors="coerce")
        groups = np.array([f"ST{int(v)}" if not np.isnan(v) else f"unk_{i}"
                           for i, v in enumerate(st)])
        print(f"grouping by sequence type: {len(set(groups))} groups")

    meta_cols = [c for c in META_FEATURES if c in gt.columns]
    M = gt[meta_cols].to_numpy(dtype=float)
    for j in range(M.shape[1]):
        c = M[:, j]
        c[np.isnan(c)] = np.nanmedian(c)

    path = args.feature_dir / f"kmer_features_k{args.k}_ml_ready.csv"
    if not path.exists():
        print(f"not found: {path}")
        return 1
    t0 = time.time()
    sids, K, kcols = load_windows(path, args.max_windows_per_genome)
    print(f"loaded {len(sids):,} windows x {len(kcols)} features in "
          f"{time.time() - t0:.0f}s")

    sid_to_g = dict(zip(gt["sample_id"], range(len(gt))))
    wg = pd.Series(sids).map(sid_to_g).to_numpy()
    keep = ~pd.isna(wg)
    wg, K = wg[keep].astype(int), K[keep]
    counts = np.bincount(wg, minlength=len(gt)).astype(float)
    weights = 1.0 / counts[wg]

    Mw = M[wg].astype(np.float32)
    MK = np.hstack([Mw, K])

    rows = []
    for C in args.C:
        for scheme in args.schemes:
            g = groups if scheme == "st" else None
            per_fold = []
            for seed, f, tr, te in splits_for(scheme, gy, g, args.seeds):
                a_m = fold_auc(Mw, wg, gy, weights, tr, te, C)
                a_mk = fold_auc(MK, wg, gy, weights, tr, te, C)
                a_k = fold_auc(K, wg, gy, weights, tr, te, C)
                if np.isnan(a_m) or np.isnan(a_mk):
                    continue
                per_fold.append((seed, f, a_m, a_k, a_mk, a_mk - a_m))
            if not per_fold:
                print(f"\n  [C={C}, {scheme}] no usable folds")
                continue
            arr = np.array([(r[2], r[3], r[4], r[5]) for r in per_fold])
            d = arr[:, 3]
            n_pos = int((d > 0).sum())
            sign_p = binomtest(n_pos, len(d), 0.5).pvalue
            try:
                w_p = wilcoxon(d).pvalue
            except ValueError:
                w_p = float("nan")

            print(f"\n  [C={C}, {scheme}]  {len(d)} folds")
            print(f"    metadata      {arr[:, 0].mean():.3f} "
                  f"+- {arr[:, 0].std():.3f}")
            print(f"    kmer only     {arr[:, 1].mean():.3f} "
                  f"+- {arr[:, 1].std():.3f}")
            print(f"    meta+kmer     {arr[:, 2].mean():.3f} "
                  f"+- {arr[:, 2].std():.3f}")
            print(f"    paired delta  {d.mean():+.3f} +- {d.std():.3f}"
                  f"   ({n_pos}/{len(d)} folds positive)")
            print(f"    sign test p {sign_p:.4f} | "
                  f"Wilcoxon p {w_p:.4f}")
            if d.mean() <= 0:
                note = ("k-mers do NOT help - the combined model is no "
                        "better than metadata")
            elif sign_p < 0.05:
                note = "consistent positive increment"
            else:
                note = "positive on average but not consistent across folds"
            print(f"    -> {note}")

            beat = arr[:, 1].mean() - arr[:, 0].mean()
            print(f"    kmer-only minus metadata: {beat:+.3f}"
                  f"  ({'clears' if beat > 0 else 'below'} the floor)")

            rows.append(dict(
                k=args.k, C=C, scheme=scheme, n_folds=len(d),
                metadata=arr[:, 0].mean(), kmer=arr[:, 1].mean(),
                meta_kmer=arr[:, 2].mean(), delta=d.mean(),
                delta_sd=d.std(), folds_positive=n_pos,
                sign_p=sign_p, wilcoxon_p=w_p,
                kmer_minus_metadata=beat))

    res = pd.DataFrame(rows)
    print("\n" + "=" * 72)
    print("SUMMARY (per-fold means)")
    print("=" * 72)
    if not res.empty:
        print(res.round(4).to_string(index=False))

    print("\n" + "=" * 72)
    print("READING THIS")
    print("=" * 72)
    print("  Two separate questions, do not conflate them:")
    print("   1. kmer_minus_metadata > 0 ?  Does sequence alone beat")
    print("      assembly metadata? This is Experiment 5's headline.")
    print("   2. delta > 0 with a small sign-test p ?  Does sequence add")
    print("      anything on top of metadata?")
    print("  Per-fold AUCs run lower and noisier than pooled ones because")
    print("  each fold holds only ~54 genomes; compare rows to each other,")
    print("  not to step 06's pooled numbers.")
    print("  If the conclusion flips with C, the combined model was")
    print("  overfitting and no claim about the increment is safe.")

    if args.out and not res.empty:
        args.out.mkdir(parents=True, exist_ok=True)
        res.to_csv(args.out / f"paired_test_k{args.k}.csv", index=False)
        print(f"\n  wrote {args.out / f'paired_test_k{args.k}.csv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())