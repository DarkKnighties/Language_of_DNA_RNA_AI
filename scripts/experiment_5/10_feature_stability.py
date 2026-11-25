#!/usr/bin/env python3
"""
Experiment 5, step 10 - what are the 6-mers actually doing?

Steps 06/08 established that k=6 adds ~+0.03 AUC on top of assembly
metadata under ST-grouped CV, while k=3 and k=4 add nothing. That is the
only evidence in this project for genuine sequence information. Before it
is claimed, it needs the obvious follow-up: IS IT THE SAME SEQUENCE
INFORMATION EACH TIME?

If the top-weighted 6-mers differ completely between folds, the model is
exploiting fold-specific noise that happens to help, and the increment
should not be described as a sequence signal. If a stable set recurs, the
claim stands and the words can be characterised.

Experiment 4's reference on the BacSPaD data: top-50 logistic-regression
words had Jaccard 0.28-0.29 between folds - unstable.

Three measures, cheapest first:
  1. Spearman correlation of the full 2,080-coefficient vectors between
     folds. No cutoff, no arbitrary N.
  2. Jaccard overlap of the top-N by |coefficient|, against both an
     analytic random baseline (~N^2/V, about 0.012 for N=50, V=2080) and
     an optional label-permutation null.
  3. Characterisation of the words that recur in every fold: GC content,
     palindromes, and which class they are enriched in.

Usage:
    python scripts/experiment_5/10_feature_stability.py
    python scripts/experiment_5/10_feature_stability.py --n-null 3
    python scripts/experiment_5/10_feature_stability.py --k 3 --top 20

Runtime: ~2 min/fold at 150 windows/genome for k=6, so ~11 min for the
5 real fits; each null permutation adds another ~11 min. Default is no
permutation null (the analytic baseline is free and usually enough).
"""

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

FEATURE_DIR = Path("data/processed/experiment_5/uk")
MANIFEST = Path("data/metadata/avian/avian_manifest_uk_ready.csv")
DIAGNOSTICS = Path("analysis/experiment_5/contig_diagnostics_uk.csv")
META_FEATURES = ["contig_count", "n50", "total_length",
                 "ambiguity_pct", "gc_pct", "longest_contig"]
POSITIVE = "Infection"
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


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


def fit_coefs(X, wg, gy, weights, splits, C, n_meta):
    """Return the k-mer coefficient vector from each fold's fit."""
    out = []
    for i, (tr_g, _) in enumerate(splits):
        tr = np.isin(wg, tr_g)
        ytr = gy[wg[tr]]
        if len(np.unique(ytr)) < 2:
            continue
        t0 = time.time()
        m = Pipeline([
            ("scale", StandardScaler()),
            ("lr", LogisticRegression(max_iter=3000, solver="liblinear",
                                      C=C)),
        ]).fit(X[tr], ytr, **{"lr__sample_weight": weights[tr]})
        coef = m.named_steps["lr"].coef_.ravel()[n_meta:]
        out.append(coef)
        print(f"    fold {i}: fitted in {time.time() - t0:.0f}s")
    return out


def pairwise_stability(coefs, kcols, top):
    rhos, jacs = [], []
    tops = [set(np.argsort(-np.abs(c))[:top]) for c in coefs]
    for i in range(len(coefs)):
        for j in range(i + 1, len(coefs)):
            rhos.append(spearmanr(coefs[i], coefs[j]).statistic)
            a, b = tops[i], tops[j]
            jacs.append(len(a & b) / len(a | b))
    return np.array(rhos), np.array(jacs), tops


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=6)
    ap.add_argument("--feature-dir", type=Path, default=FEATURE_DIR)
    ap.add_argument("--manifest", type=Path, default=MANIFEST)
    ap.add_argument("--diagnostics", type=Path, default=DIAGNOSTICS)
    ap.add_argument("--max-windows-per-genome", type=int, default=150)
    ap.add_argument("--C", type=float, default=0.01,
                    help="step 08 found C=0.01 best behaved under "
                         "ST-grouping")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--top", type=int, default=50,
                    help="matches Experiment 4's top-50 reference")
    ap.add_argument("--n-null", type=int, default=0,
                    help="label-permutation null fits (each ~1 CV pass)")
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

    st = pd.to_numeric(gt["st"], errors="coerce")
    groups = np.array([f"ST{int(v)}" if not np.isnan(v) else f"unk_{i}"
                       for i, v in enumerate(st)])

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
    X = np.hstack([M[wg].astype(np.float32), K])

    splits = list(StratifiedGroupKFold(5, shuffle=True,
                                       random_state=args.seed
                                       ).split(np.zeros(len(gy)), gy,
                                               groups))

    print(f"\nfitting meta+kmer_k{args.k} per fold (C={args.C})...")
    coefs = fit_coefs(X, wg, gy, weights, splits, args.C, len(meta_cols))
    if len(coefs) < 2:
        print("  too few usable folds")
        return 1

    rhos, jacs, tops = pairwise_stability(coefs, kcols, args.top)
    V = len(kcols)
    analytic = (args.top ** 2 / V) / (2 * args.top - args.top ** 2 / V)

    print("\n" + "=" * 72)
    print("1. FULL COEFFICIENT-VECTOR STABILITY (Spearman, all features)")
    print("=" * 72)
    print(f"  {len(rhos)} fold pairs: mean rho {rhos.mean():+.3f}, "
          f"sd {rhos.std():.3f}, range "
          f"[{rhos.min():+.3f}, {rhos.max():+.3f}]")
    print("  rho near 0 = the model weights different words each fold.")
    print("  rho near 1 = the same words, same directions, every fold.")

    print("\n" + "=" * 72)
    print(f"2. TOP-{args.top} OVERLAP (Jaccard)")
    print("=" * 72)
    print(f"  observed: mean {jacs.mean():.3f}, sd {jacs.std():.3f}, "
          f"range [{jacs.min():.3f}, {jacs.max():.3f}]")
    print(f"  random baseline for top-{args.top} of {V}: ~{analytic:.3f}")
    print(f"  Experiment 4 reference (BacSPaD, top-50): 0.28-0.29")

    if args.n_null:
        print(f"\n  label-permutation null ({args.n_null} fits)...")
        rng = np.random.default_rng(0)
        null_j = []
        for n in range(args.n_null):
            yp = rng.permutation(gy)
            cf = fit_coefs(X, wg, yp, weights, splits, args.C,
                           len(meta_cols))
            if len(cf) >= 2:
                _, nj, _ = pairwise_stability(cf, kcols, args.top)
                null_j.append(nj.mean())
                print(f"    null {n}: mean Jaccard {nj.mean():.3f}")
        if null_j:
            null_j = np.array(null_j)
            print(f"  null mean {null_j.mean():.3f} "
                  f"(sd {null_j.std():.3f})")
            print(f"  observed {jacs.mean():.3f} vs null "
                  f"{null_j.mean():.3f}")

    # ---- 3. the recurring words ----------------------------------------
    counts_top = np.zeros(V, dtype=int)
    for t in tops:
        for i in t:
            counts_top[i] += 1
    n_folds = len(coefs)
    mean_coef = np.mean(np.vstack(coefs), axis=0)

    print("\n" + "=" * 72)
    print(f"3. WORDS IN THE TOP-{args.top} OF EVERY FOLD")
    print("=" * 72)
    recur = np.where(counts_top == n_folds)[0]
    print(f"  in all {n_folds} folds: {len(recur)}")
    for c in range(n_folds - 1, 0, -1):
        print(f"  in >= {c} folds: {int((counts_top >= c).sum())}")

    if len(recur):
        print(f"\n  {'word':<10} {'mean coef':>11} {'GC':>6} {'palindrome':>11}")
        rows = []
        for i in sorted(recur, key=lambda j: -abs(mean_coef[j])):
            w = kcols[i].replace("kmer_", "")
            gc = (w.count("G") + w.count("C")) / len(w) if w else 0
            pal = (w == revcomp(w)) if set(w) <= set("ACGT") else False
            direction = POSITIVE if mean_coef[i] > 0 else "Asymptomatic"
            print(f"  {w:<10} {mean_coef[i]:>+11.4f} {gc:>6.2f} "
                  f"{str(pal):>11}   -> {direction}")
            rows.append(dict(word=w, mean_coef=mean_coef[i], gc=gc,
                             palindrome=pal, direction=direction,
                             folds=int(counts_top[i])))
        rec_df = pd.DataFrame(rows)
        print(f"\n  GC of recurring words: mean {rec_df['gc'].mean():.3f} "
              f"(all 6-mers average 0.5 by construction)")
        print(f"  direction split: "
              f"{int((rec_df['direction'] == POSITIVE).sum())} toward "
              f"{POSITIVE}, "
              f"{int((rec_df['direction'] != POSITIVE).sum())} toward "
              f"Asymptomatic")
    else:
        rec_df = pd.DataFrame()

    print("\n" + "=" * 72)
    print("READING THIS")
    print("=" * 72)
    print("  The increment is a genuine sequence signal only if the model")
    print("  weights the SAME words each fold. High Spearman rho and a")
    print("  Jaccard well above the random baseline support that. A rho")
    print("  near zero with Jaccard near baseline means the +0.03 comes")
    print("  from fold-specific noise and should not be reported as")
    print("  sequence content, whatever its AUC.")
    print("  If recurring words are strongly GC-skewed, the signal is")
    print("  likely GC in disguise - the confound step 02c measured at")
    print("  AUC 0.58 on its own.")

    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"fold_pair_rho": rhos}).to_csv(
            args.out / f"stability_rho_k{args.k}.csv", index=False)
        pd.DataFrame({"fold_pair_jaccard": jacs}).to_csv(
            args.out / f"stability_jaccard_k{args.k}.csv", index=False)
        pd.DataFrame({"word": [c.replace("kmer_", "") for c in kcols],
                      "mean_coef": mean_coef,
                      "folds_in_top": counts_top}).to_csv(
            args.out / f"coef_summary_k{args.k}.csv", index=False)
        if not rec_df.empty:
            rec_df.to_csv(args.out / f"recurring_words_k{args.k}.csv",
                          index=False)
        print(f"\n  wrote results to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
