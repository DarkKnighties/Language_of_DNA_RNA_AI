#!/usr/bin/env python3
"""
Experiment 5, step 02c - the metadata-only floor.

02b showed two assembly-metadata differences surviving phylogroup
centring in the single-lab cohort: ambiguity (Cliff d -0.24) and GC
(-0.21). Cliff's delta maps straight onto AUC - AUC = (|d|+1)/2 - so
those are already classifiers worth ~0.62 and ~0.60 on their own.

That means the 6-mer sequence model is not competing against 0.5. It is
competing against whatever a model built ONLY on assembly metadata can
reach, using no sequence at all. This script measures that floor under
the same CV schemes the sequence model will face, so the headline
number has something honest to be compared against.

It also fixes the ST matching bug in 02b (the st column is float64
because of nulls, so string comparison against "117" silently failed).

Usage:
    python scripts/experiment_5/02c_metadata_baseline.py
    python scripts/experiment_5/02c_metadata_baseline.py \
        --table analysis/experiment_5/contig_diagnostics_uk.csv \
        --out analysis/experiment_5/metadata_baseline

Read-only except --out. Needs pandas, numpy, scipy, scikit-learn.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, LeaveOneGroupOut
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

TABLE = Path("analysis/experiment_5/contig_diagnostics_uk.csv")
FEATURES = ["contig_count", "n50", "total_length", "ambiguity_pct", "gc_pct"]
LONGEST = "longest_contig"
SEEDS = (0, 1, 2)
N_PERM = 200


def model():
    # Same shape as Experiment 1's baseline: scaler inside the pipeline,
    # C left at the default so nothing is tuned on the test fold.
    return Pipeline([
        ("scale", StandardScaler()),
        ("lr", LogisticRegression(max_iter=2000, solver="liblinear")),
    ])


def univariate_auc(x, y):
    """Exact AUC for one variable from the Mann-Whitney U statistic."""
    x = np.asarray(x, dtype=float)
    ok = ~np.isnan(x)
    x, y = x[ok], np.asarray(y)[ok]
    a, b = x[y == 1], x[y == 0]
    if len(a) < 3 or len(b) < 3:
        return float("nan"), float("nan")
    u, p = mannwhitneyu(a, b, alternative="two-sided")
    return u / (len(a) * len(b)), p


def cv_auc(X, y, groups=None, seeds=SEEDS):
    """Pooled out-of-fold AUC, averaged over seeds."""
    aucs = []
    for seed in seeds:
        oof = np.full(len(y), np.nan)
        if groups is None:
            splitter = StratifiedKFold(n_splits=5, shuffle=True,
                                       random_state=seed).split(X, y)
        else:
            # Leave-one-group-out, pooled. Deterministic, so one pass.
            splitter = LeaveOneGroupOut().split(X, y, groups)
        for tr, te in splitter:
            if len(np.unique(y[tr])) < 2:
                continue
            m = model().fit(X[tr], y[tr])
            oof[te] = m.predict_proba(X[te])[:, 1]
        ok = ~np.isnan(oof)
        if len(np.unique(y[ok])) == 2:
            aucs.append(roc_auc_score(y[ok], oof[ok]))
        if groups is not None:
            break          # LOGO is deterministic
    return (float(np.mean(aucs)), float(np.std(aucs))) if aucs \
        else (float("nan"), float("nan"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", type=Path, default=TABLE)
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--n-perm", type=int, default=N_PERM)
    args = ap.parse_args()

    if not args.table.exists():
        print(f"table not found: {args.table}\nRun 02a with --out first.")
        return 1

    df = pd.read_csv(args.table)
    df = df[df["population"].isin(["Infection", "Asymptomatic"])].copy()
    y = (df["population"] == "Infection").astype(int).to_numpy()
    print(f"{len(df)} genomes: {int(y.sum())} Infection, "
          f"{int((1 - y).sum())} Asymptomatic")

    feats = [c for c in FEATURES + [LONGEST] if c in df.columns]
    print(f"metadata features: {feats}")

    # ---- 1. univariate ---------------------------------------------------
    print("\n" + "=" * 72)
    print("1. SINGLE-VARIABLE AUC (no sequence, no model fitting)")
    print("=" * 72)
    print(f"  {'variable':<18} {'AUC':>7} {'|AUC-0.5|':>11} {'p':>10}")
    for f in feats:
        a, p = univariate_auc(df[f], y)
        print(f"  {f:<18} {a:>7.3f} {abs(a - 0.5):>11.3f} {p:>10.4f}"
              f"{'  *' if p < 0.05 else ''}")
    print("\n  AUC below 0.5 just means the variable runs the other way;")
    print("  a classifier uses whichever direction helps, so read |AUC-0.5|.")

    # ---- 2. multivariate, several CV schemes -----------------------------
    X = df[feats].to_numpy(dtype=float)
    X = np.nan_to_num(X, nan=np.nanmedian(X, axis=0).repeat(1))
    for j in range(X.shape[1]):
        col = df[feats[j]].to_numpy(dtype=float)
        if np.isnan(col).any():
            X[np.isnan(col), j] = np.nanmedian(col)

    print("\n" + "=" * 72)
    print("2. MULTIVARIATE METADATA MODEL - THE FLOOR TO BEAT")
    print("=" * 72)

    rows = []
    a, s = cv_auc(X, y, None)
    rows.append(("random genome folds (5-fold x3)", a, s))

    if "phylogroup" in df.columns:
        g = df["phylogroup"].fillna("NA").astype(str).to_numpy()
        a, s = cv_auc(X, y, g)
        rows.append(("leave-one-phylogroup-out", a, s))

    if "st" in df.columns:
        # FIX for 02b: st is float64 because of nulls. Normalise to a
        # clean string, and give each null its own singleton group so
        # unknown-ST genomes are never grouped together.
        st = pd.to_numeric(df["st"], errors="coerce")
        g = np.array([
            f"ST{int(v)}" if not np.isnan(v) else f"unknown_{i}"
            for i, v in enumerate(st)
        ])
        n_known = int((~np.isnan(st)).sum())
        print(f"  (ST groups: {n_known} genomes with a known ST, "
              f"{len(st) - n_known} singletons)")
        a, s = cv_auc(X, y, g)
        rows.append(("leave-one-ST-out", a, s))

    print(f"\n  {'scheme':<34} {'AUC':>7} {'sd':>7}")
    for name, a, s in rows:
        print(f"  {name:<34} {a:>7.3f} {s:>7.3f}")

    # ---- 3. permutation null --------------------------------------------
    print("\n" + "=" * 72)
    print(f"3. LABEL-PERMUTATION NULL ({args.n_perm} permutations, random folds)")
    print("=" * 72)
    rng = np.random.default_rng(0)
    null = []
    for _ in range(args.n_perm):
        yp = rng.permutation(y)
        a, _ = cv_auc(X, yp, None, seeds=(0,))
        if not np.isnan(a):
            null.append(a)
    null = np.array(null)
    if null.size:
        print(f"  mean {null.mean():.3f}  sd {null.std():.3f}  "
              f"95th {np.percentile(null, 95):.3f}  "
              f"99th {np.percentile(null, 99):.3f}")
        real = rows[0][1]
        print(f"  observed (random folds): {real:.3f}  -> "
              f"{100 * (null >= real).mean():.1f}% of nulls at or above it")

    # ---- 4. the ST117 question 02b failed to answer ---------------------
    print("\n" + "=" * 72)
    print("4. APEC LINEAGES (st parsed numerically this time)")
    print("=" * 72)
    if "st" in df.columns:
        st = pd.to_numeric(df["st"], errors="coerce")
        for target in (117, 95, 10):
            sel = st == target
            n = int(sel.sum())
            if n == 0:
                print(f"  ST{target}: none in this cohort")
                continue
            ni = int((sel & (y == 1)).sum())
            print(f"  ST{target}: {n} genomes ({ni} Inf / {n - ni} Asy)")
            for f in ("contig_count", "gc_pct", "ambiguity_pct"):
                if f not in df.columns:
                    continue
                a = df.loc[sel, f]
                b = df.loc[~sel, f]
                try:
                    _, p = mannwhitneyu(a.dropna(), b.dropna(),
                                        alternative="two-sided")
                except ValueError:
                    p = float("nan")
                print(f"    {f:<16} median {a.median():>12,.4f} vs "
                      f"{b.median():>12,.4f}   p {p:.4f}"
                      f"{'  *' if p < 0.05 else ''}")

    print("\n" + "=" * 72)
    print("HOW TO USE THIS")
    print("=" * 72)
    print("  The leave-one-ST-out and leave-one-phylogroup-out numbers are")
    print("  the floor. A 6-mer model under the SAME scheme has to clear")
    print("  them by a visible margin before any of its performance can be")
    print("  called a sequence signal rather than assembly metadata.")
    print("  Mitigations already planned: drop windows containing ambiguous")
    print("  bases, and run Exp 1's composition baseline as a required")
    print("  control (it scored 0.556 against 6-mer's 0.788 in Exp 1).")

    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows, columns=["scheme", "auc", "sd"]).to_csv(
            args.out / "metadata_floor.csv", index=False)
        pd.DataFrame({
            "variable": feats,
            "auc": [univariate_auc(df[f], y)[0] for f in feats],
            "p": [univariate_auc(df[f], y)[1] for f in feats],
        }).to_csv(args.out / "univariate_auc.csv", index=False)
        if null.size:
            pd.DataFrame({"auc": null}).to_csv(
                args.out / "permutation_null.csv", index=False)
        print(f"\n  wrote results to {args.out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
