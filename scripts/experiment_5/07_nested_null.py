#!/usr/bin/env python3
"""
Experiment 5, step 07 - is the nested k-mer increment real?

Step 06 found that adding 2,080 6-mer features to 6 assembly-metadata
features raises genome-level AUC by +0.026 to +0.049, consistently
(7/7 comparisons positive), while k=3 and k=4 add nothing. The
consistency is suggestive but nothing has tested it against a null, and
with 2,086 features over 271 genomes a small gain can be variance.

Two nulls, and the first is the one that matters:

  NULL A (primary) - shuffle the k-mer block across genomes, keeping
    labels and metadata intact. The k-mer features then carry no label
    information but retain their dimensionality, scale and covariance
    structure, and the metadata signal is untouched. This asks exactly
    the right question: does bolting 2,080 uninformative features onto
    6 informative ones inflate cross-validated AUC by chance?

  NULL B (sanity check) - permute labels. The classic null. Destroys
    the metadata signal too, so it cannot test the increment, but it
    confirms the pipeline returns ~0.5 on noise.

Genome-level models make this feasible: k-mer frequencies are averaged
over each genome's windows, so the design matrix is 271 x 2,080 instead
of 40,609 x 2,080 and a fit takes milliseconds instead of 130 seconds.
Averaging uses ALL windows (no 150/genome cap needed), so these numbers
also cross-check step 06's window-level results.

Usage:
    python scripts/experiment_5/07_nested_null.py --k 6
    python scripts/experiment_5/07_nested_null.py --k 3 4 6 --n-perm 500
    python scripts/experiment_5/07_nested_null.py --k 6 --rebuild

Aggregated matrices are cached, so re-runs skip the CSV read.
Needs pandas, numpy, scikit-learn.
"""

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

FEATURE_DIR = Path("data/processed/experiment_5/uk")
MANIFEST = Path("data/metadata/avian/avian_manifest_uk_ready.csv")
DIAGNOSTICS = Path("analysis/experiment_5/contig_diagnostics_uk.csv")
CACHE_DIR = Path("analysis/experiment_5/train")

META_FEATURES = ["contig_count", "n50", "total_length",
                 "ambiguity_pct", "gc_pct", "longest_contig"]
POSITIVE = "Infection"
CHUNK = 20_000


def model():
    return Pipeline([
        ("scale", StandardScaler()),
        ("lr", LogisticRegression(max_iter=2000, solver="liblinear")),
    ])


def aggregate(path: Path, sample_ids: list[str], cache: Path,
              rebuild: bool = False):
    """Mean k-mer frequency per genome, read in chunks. Cached."""
    if cache.exists() and not rebuild:
        z = np.load(cache, allow_pickle=True)
        if list(z["sample_ids"]) == list(sample_ids):
            return z["X"], list(z["cols"])
        print("  cache sample_ids differ from manifest - rebuilding")

    head = pd.read_csv(path, nrows=0)
    cols = [c for c in head.columns if c.startswith("kmer_")]
    idx = {s: i for i, s in enumerate(sample_ids)}
    total = np.zeros((len(sample_ids), len(cols)), dtype=np.float64)
    count = np.zeros(len(sample_ids), dtype=np.int64)

    t0 = time.time()
    n_rows = 0
    reader = pd.read_csv(path, usecols=["sample_id"] + cols,
                         dtype={c: np.float32 for c in cols},
                         chunksize=CHUNK)
    for chunk in reader:
        gi = chunk["sample_id"].map(idx)
        ok = gi.notna()
        if not ok.any():
            continue
        gi = gi[ok].to_numpy(dtype=int)
        vals = chunk.loc[ok, cols].to_numpy(dtype=np.float64)
        np.add.at(total, gi, vals)
        np.add.at(count, gi, 1)
        n_rows += len(chunk)

    missing = count == 0
    if missing.any():
        print(f"  WARNING: {int(missing.sum())} genomes had no windows")
        count[missing] = 1
    X = (total / count[:, None]).astype(np.float64)
    print(f"  aggregated {n_rows:,} windows -> {X.shape} "
          f"in {time.time() - t0:.0f}s "
          f"(windows/genome: min {int(count.min())}, "
          f"median {int(np.median(count))}, max {int(count.max())})")

    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache, X=X, cols=np.array(cols, dtype=object),
                        sample_ids=np.array(sample_ids, dtype=object))
    return X, cols


def cv_auc(X, y, scheme, groups, seeds):
    """Pooled out-of-fold AUC, averaged over seeds."""
    out = []
    for seed in seeds:
        if scheme == "random":
            splits = StratifiedKFold(5, shuffle=True,
                                     random_state=seed).split(X, y)
        else:
            splits = StratifiedGroupKFold(5, shuffle=True,
                                          random_state=seed
                                          ).split(X, y, groups)
        p = np.full(len(y), np.nan)
        for tr, te in splits:
            if len(np.unique(y[tr])) < 2:
                continue
            p[te] = model().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
        ok = ~np.isnan(p)
        if len(np.unique(y[ok])) == 2:
            out.append(roc_auc_score(y[ok], p[ok]))
    return float(np.mean(out)) if out else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, nargs="+", default=[6])
    ap.add_argument("--feature-dir", type=Path, default=FEATURE_DIR)
    ap.add_argument("--manifest", type=Path, default=MANIFEST)
    ap.add_argument("--diagnostics", type=Path, default=DIAGNOSTICS)
    ap.add_argument("--cache-dir", type=Path, default=CACHE_DIR)
    ap.add_argument("--schemes", nargs="+", default=["random", "st"])
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("--null-seeds", type=int, nargs="+", default=[0],
                    help="seeds per permutation (1 keeps the null fast)")
    ap.add_argument("--n-perm", type=int, default=200)
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    man = pd.read_csv(args.manifest)
    man = man[man["fasta_exists"]].reset_index(drop=True)
    diag = pd.read_csv(args.diagnostics)
    gt = man.merge(diag[["genome_id"] + [c for c in META_FEATURES
                                         if c in diag.columns]],
                   on="genome_id", how="left")
    y = (gt["pathogenicity_label"] == POSITIVE).astype(int).to_numpy()
    sample_ids = gt["sample_id"].tolist()
    print(f"{len(gt)} genomes: {int(y.sum())} {POSITIVE}, "
          f"{int((1 - y).sum())} other")

    st = pd.to_numeric(gt["st"], errors="coerce")
    groups = np.array([f"ST{int(v)}" if not np.isnan(v) else f"unk_{i}"
                       for i, v in enumerate(st)])

    meta_cols = [c for c in META_FEATURES if c in gt.columns]
    M = gt[meta_cols].to_numpy(dtype=float)
    for j in range(M.shape[1]):
        col = M[:, j]
        col[np.isnan(col)] = np.nanmedian(col)
    print(f"metadata features: {meta_cols}")

    rows, nulls = [], []

    for k in args.k:
        path = args.feature_dir / f"kmer_features_k{k}_ml_ready.csv"
        if not path.exists():
            print(f"\nskipping k={k}: {path} not found")
            continue
        print("\n" + "=" * 72)
        print(f"k = {k}")
        print("=" * 72)
        K, cols = aggregate(path, sample_ids,
                            args.cache_dir / f"genome_level_k{k}.npz",
                            args.rebuild)
        MK = np.hstack([M, K])

        for scheme in args.schemes:
            a_m = cv_auc(M, y, scheme, groups, args.seeds)
            a_k = cv_auc(K, y, scheme, groups, args.seeds)
            a_mk = cv_auc(MK, y, scheme, groups, args.seeds)
            delta = a_mk - a_m
            print(f"\n  [{scheme}]  metadata {a_m:.3f} | "
                  f"kmer {a_k:.3f} | meta+kmer {a_mk:.3f} | "
                  f"delta {delta:+.3f}")
            rows.append(dict(k=k, scheme=scheme, metadata=a_m,
                             kmer=a_k, meta_kmer=a_mk, delta=delta))

            # ---- NULL A: shuffle the k-mer block across genomes -------
            t0 = time.time()
            rng = np.random.default_rng(12345)
            dn = []
            for _ in range(args.n_perm):
                perm = rng.permutation(len(y))
                MKs = np.hstack([M, K[perm]])
                a = cv_auc(MKs, y, scheme, groups, args.null_seeds)
                b = cv_auc(M, y, scheme, groups, args.null_seeds)
                if not (np.isnan(a) or np.isnan(b)):
                    dn.append(a - b)
            dn = np.array(dn)
            if dn.size:
                p = float((dn >= delta).mean())
                print(f"    NULL A (k-mers shuffled, {dn.size} perms): "
                      f"mean {dn.mean():+.3f}, sd {dn.std():.3f}, "
                      f"95th {np.percentile(dn, 95):+.3f}, "
                      f"99th {np.percentile(dn, 99):+.3f}")
                print(f"    observed delta {delta:+.3f}  ->  p = {p:.4f}"
                      f"   ({time.time() - t0:.0f}s)")
                verdict = ("REAL - clears the dimensionality null"
                           if p < 0.05 else
                           "NOT ESTABLISHED - within what 2,080 "
                           "uninformative features buy")
                print(f"    {verdict}")
                nulls.append(dict(k=k, scheme=scheme, null="A_shuffle_kmer",
                                  observed=delta, null_mean=float(dn.mean()),
                                  null_sd=float(dn.std()),
                                  null_p95=float(np.percentile(dn, 95)),
                                  p=p, n=int(dn.size)))

            # ---- NULL B: permute labels (sanity check) ----------------
            rng = np.random.default_rng(999)
            lb = []
            for _ in range(max(args.n_perm // 4, 25)):
                yp = rng.permutation(y)
                a = cv_auc(MK, yp, scheme, groups, args.null_seeds)
                if not np.isnan(a):
                    lb.append(a)
            lb = np.array(lb)
            if lb.size:
                print(f"    NULL B (labels permuted, {lb.size} perms): "
                      f"meta+kmer AUC mean {lb.mean():.3f}, "
                      f"sd {lb.std():.3f}, 95th "
                      f"{np.percentile(lb, 95):.3f}")
                print(f"      observed meta+kmer {a_mk:.3f} -> "
                      f"{100 * (lb >= a_mk).mean():.1f}% of nulls at or "
                      f"above")
                nulls.append(dict(k=k, scheme=scheme, null="B_permute_label",
                                  observed=a_mk, null_mean=float(lb.mean()),
                                  null_sd=float(lb.std()),
                                  null_p95=float(np.percentile(lb, 95)),
                                  p=float((lb >= a_mk).mean()),
                                  n=int(lb.size)))

    res = pd.DataFrame(rows)
    nul = pd.DataFrame(nulls)

    print("\n" + "=" * 72)
    print("GENOME-LEVEL SUMMARY (cross-check on step 06's window models)")
    print("=" * 72)
    if not res.empty:
        print(res.round(3).to_string(index=False))

    print("\n" + "=" * 72)
    print("READING THIS")
    print("=" * 72)
    print("  NULL A is the test that decides the step 06 finding. It asks")
    print("  whether adding 2,080 features that carry NO label")
    print("  information still raises cross-validated AUC. If the observed")
    print("  delta sits inside that distribution, the +0.03 increment is")
    print("  dimensionality, not sequence content, and the report should")
    print("  say so. If it clears the 95th percentile, 6-mers really do")
    print("  carry information assembly metadata lacks - small, but real.")
    print("  NULL B only confirms the pipeline returns ~0.5 on noise.")
    print("  Genome-level AUCs here should track step 06's window-level")
    print("  numbers; a large discrepancy means window aggregation, not")
    print("  the features, was doing the work.")

    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        if not res.empty:
            res.to_csv(args.out / "nested_observed.csv", index=False)
        if not nul.empty:
            nul.to_csv(args.out / "nested_nulls.csv", index=False)
        print(f"\n  wrote results to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
