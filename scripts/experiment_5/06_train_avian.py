#!/usr/bin/env python3
"""
Experiment 5, step 06 - does sequence beat assembly metadata?

Step 02c established the floor: assembly metadata alone, with no
sequence whatsoever, classifies the label at AUC 0.680 (random folds)
and 0.619 (leave-one-ST-out). So the question is not whether a k-mer
model beats chance. It is whether a k-mer model beats metadata under
the SAME cross-validation scheme. That is the brief's Task 5 - "whether
the model is learning meaningful sequence patterns or simply memorizing
superficial characteristics such as sequence length or composition."

Model matches Experiment 1 so the numbers are comparable: windows are
the training rows, StandardScaler inside the pipeline, LogisticRegression
with liblinear at default C (never tuned), each genome weighted equally
regardless of how many windows it contributed, and a genome's score is
the mean predicted probability over its windows. AUC is computed at
genome level.

The ladder, all under identical folds:

  metadata          6 assembly features, no sequence      (the floor)
  metadata_no_amb   5, dropping ambiguity_pct             (fairer floor:
                    the k-mer features no longer see N-containing
                    windows, so comparing against a floor that still
                    exploits ambiguity would understate the sequence
                    model)
  kmer_k3          32 canonical 3-mers = composition      (Exp 1's
                    composition control, for free)
  kmer_k4         136
  kmer_k6        2080
  meta+kmer_k6   2086 nested: does sequence add anything beyond
                    metadata?

Usage:
    # fast first look - composition only
    python scripts/experiment_5/06_train_avian.py --k 3

    # the headline
    python scripts/experiment_5/06_train_avian.py --k 6 \\
        --max-windows-per-genome 150

    # everything
    python scripts/experiment_5/06_train_avian.py --k 3 4 6 \\
        --out analysis/experiment_5/train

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
from sklearn.model_selection import (
    LeaveOneGroupOut,
    StratifiedGroupKFold,
    StratifiedKFold,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

FEATURE_DIR = Path("data/processed/experiment_5/uk")
MANIFEST = Path("data/metadata/avian/avian_manifest_uk_ready.csv")
DIAGNOSTICS = Path("analysis/experiment_5/contig_diagnostics_uk.csv")

META_FEATURES = ["contig_count", "n50", "total_length",
                 "ambiguity_pct", "gc_pct", "longest_contig"]
POSITIVE = "Infection"
SEEDS = (0, 1, 2)


def model():
    return Pipeline([
        ("scale", StandardScaler()),
        ("lr", LogisticRegression(max_iter=2000, solver="liblinear")),
    ])


def load_windows(path: Path, cap: int | None, seed: int = 0):
    """Window table as float32. Returns (meta_df, X, feature_names)."""
    head = pd.read_csv(path, nrows=0)
    kmer_cols = [c for c in head.columns if c.startswith("kmer_")]
    meta_cols = [c for c in ("sample_id", "pathogenicity_label",
                             "valid_kmer_count") if c in head.columns]
    dtypes = {c: np.float32 for c in kmer_cols}

    df = pd.read_csv(path, usecols=meta_cols + kmer_cols, dtype=dtypes)

    if cap is not None:
        rng = np.random.default_rng(seed)
        keep = (
            df.groupby("sample_id", sort=False)
              .apply(lambda g: g.sample(min(len(g), cap), random_state=seed)
                     .index.to_numpy(), include_groups=False)
        )
        idx = np.concatenate(keep.to_numpy())
        df = df.loc[np.sort(idx)].reset_index(drop=True)

    X = df[kmer_cols].to_numpy(dtype=np.float32, copy=False)
    return df[meta_cols], X, kmer_cols


def genome_splits(scheme, gy, groups, seeds=SEEDS):
    """Yield (name, list of (train_genome_idx, test_genome_idx))."""
    if scheme == "random":
        for seed in seeds:
            skf = StratifiedKFold(n_splits=5, shuffle=True,
                                  random_state=seed)
            yield f"random(seed {seed})", list(skf.split(gy, gy))
    elif scheme == "phylogroup":
        logo = LeaveOneGroupOut()
        yield "leave-one-phylogroup-out", list(
            logo.split(np.zeros(len(gy)), gy, groups))
    else:  # st
        for seed in seeds:
            sgk = StratifiedGroupKFold(n_splits=5, shuffle=True,
                                       random_state=seed)
            yield f"ST-grouped(seed {seed})", list(
                sgk.split(np.zeros(len(gy)), gy, groups))


def evaluate(Xw, w_genome_idx, gy, weights, splits):
    """Genome-level pooled AUC over one set of folds."""
    scores = np.full(len(gy), np.nan)
    for tr_g, te_g in splits:
        if len(np.unique(gy[tr_g])) < 2:
            continue
        tr_mask = np.isin(w_genome_idx, tr_g)
        te_mask = np.isin(w_genome_idx, te_g)
        if tr_mask.sum() == 0 or te_mask.sum() == 0:
            continue
        yw = gy[w_genome_idx[tr_mask]]
        m = model().fit(Xw[tr_mask], yw,
                        **{"lr__sample_weight": weights[tr_mask]})
        p = m.predict_proba(Xw[te_mask])[:, 1]
        gi = w_genome_idx[te_mask]
        # mean window probability per genome
        s = np.bincount(gi, weights=p, minlength=len(gy))
        n = np.bincount(gi, minlength=len(gy))
        hit = n > 0
        scores[hit] = s[hit] / n[hit]
    ok = ~np.isnan(scores)
    if len(np.unique(gy[ok])) < 2:
        return float("nan")
    return roc_auc_score(gy[ok], scores[ok])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, nargs="+", default=[3])
    ap.add_argument("--feature-dir", type=Path, default=FEATURE_DIR)
    ap.add_argument("--manifest", type=Path, default=MANIFEST)
    ap.add_argument("--diagnostics", type=Path, default=DIAGNOSTICS)
    ap.add_argument("--max-windows-per-genome", type=int, default=None,
                    help="cap windows per genome (equalises contribution "
                         "and cuts runtime; omit to use all)")
    ap.add_argument("--schemes", nargs="+",
                    default=["random", "st", "phylogroup"])
    ap.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    for p in (args.manifest, args.diagnostics):
        if not p.exists():
            print(f"missing: {p}")
            return 1

    # ---- genome table ---------------------------------------------------
    man = pd.read_csv(args.manifest)
    man = man[man["fasta_exists"]].copy()
    diag = pd.read_csv(args.diagnostics)
    gt = man.merge(
        diag[["genome_id"] + [c for c in META_FEATURES if c in diag.columns]],
        on="genome_id", how="left", suffixes=("", "_d"))

    gt = gt.reset_index(drop=True)
    gt["gidx"] = np.arange(len(gt))
    gy = (gt["pathogenicity_label"] == POSITIVE).astype(int).to_numpy()
    print(f"{len(gt)} genomes: {int(gy.sum())} {POSITIVE}, "
          f"{int((1 - gy).sum())} other")

    st = pd.to_numeric(gt["st"], errors="coerce")
    g_st = np.array([f"ST{int(v)}" if not np.isnan(v) else f"unk_{i}"
                     for i, v in enumerate(st)])
    g_pg = gt["phylogroup"].fillna("NA").astype(str).to_numpy()
    print(f"grouping: {len(set(g_st))} ST groups, "
          f"{len(set(g_pg))} phylogroups")

    meta_cols = [c for c in META_FEATURES if c in gt.columns]
    M = gt[meta_cols].to_numpy(dtype=float)
    for j in range(M.shape[1]):
        col = M[:, j]
        if np.isnan(col).any():
            col[np.isnan(col)] = np.nanmedian(col)
    meta_no_amb = [c for c in meta_cols if c != "ambiguity_pct"]
    M_no_amb = gt[meta_no_amb].to_numpy(dtype=float)
    M_no_amb = np.nan_to_num(M_no_amb, nan=0.0)

    results = []

    def run(name, Xw, w_gidx, weights):
        for scheme in args.schemes:
            groups = {"st": g_st, "phylogroup": g_pg}.get(scheme)
            aucs = []
            for label, splits in genome_splits(scheme, gy, groups,
                                               tuple(args.seeds)):
                t0 = time.time()
                a = evaluate(Xw, w_gidx, gy, weights, splits)
                aucs.append(a)
                print(f"    {name:<16} {label:<26} AUC {a:.3f}  "
                      f"({time.time() - t0:.0f}s)")
            results.append({
                "model": name,
                "n_features": Xw.shape[1],
                "scheme": scheme,
                "auc_mean": float(np.nanmean(aucs)),
                "auc_sd": float(np.nanstd(aucs)),
            })

    # ---- genome-level metadata models (one row per genome) --------------
    print("\n" + "=" * 72)
    print("METADATA MODELS (no sequence) - the floor")
    print("=" * 72)
    gidx_self = np.arange(len(gt))
    w_ones = np.ones(len(gt))
    run("metadata", M, gidx_self, w_ones)
    run("metadata_no_amb", M_no_amb, gidx_self, w_ones)

    # ---- k-mer models ---------------------------------------------------
    for k in args.k:
        path = args.feature_dir / f"kmer_features_k{k}_ml_ready.csv"
        if not path.exists():
            print(f"\n  skipping k={k}: {path} not found")
            continue
        print("\n" + "=" * 72)
        print(f"K-MER MODEL k={k}" + ("  (= composition baseline)"
                                      if k == 3 else ""))
        print("=" * 72)
        t0 = time.time()
        wmeta, Xw, cols = load_windows(path, args.max_windows_per_genome)
        print(f"  loaded {len(wmeta):,} windows x {len(cols)} features "
              f"({Xw.nbytes / 1e9:.2f} GB) in {time.time() - t0:.0f}s")

        sid_to_gidx = dict(zip(gt["sample_id"], gt["gidx"]))
        w_gidx = wmeta["sample_id"].map(sid_to_gidx).to_numpy()
        keep = ~pd.isna(w_gidx)
        if (~keep).any():
            print(f"  dropping {int((~keep).sum()):,} windows whose "
                  f"sample_id is not in the manifest")
            Xw, w_gidx = Xw[keep], w_gidx[keep]
            wmeta = wmeta[keep]
        w_gidx = w_gidx.astype(int)

        # Equal genome weight: each genome's windows sum to 1.
        counts = np.bincount(w_gidx, minlength=len(gt)).astype(float)
        weights = 1.0 / counts[w_gidx]
        print(f"  windows/genome: min {int(counts[counts > 0].min())}, "
              f"median {int(np.median(counts[counts > 0]))}, "
              f"max {int(counts.max())}")

        run(f"kmer_k{k}", Xw, w_gidx, weights)

        # Nested: metadata broadcast to windows, concatenated with k-mers.
        Mw = M[w_gidx].astype(np.float32)
        Xn = np.hstack([Mw, Xw])
        run(f"meta+kmer_k{k}", Xn, w_gidx, weights)
        del Xn, Mw, Xw

    # ---- table ----------------------------------------------------------
    res = pd.DataFrame(results)
    print("\n" + "=" * 72)
    print("SUMMARY - genome-level AUC")
    print("=" * 72)
    piv = res.pivot_table(index=["model", "n_features"],
                          columns="scheme", values="auc_mean")
    print(piv.round(3).to_string())

    print("\n" + "=" * 72)
    print("READING THIS")
    print("=" * 72)
    print("  Compare each k-mer row against metadata_no_amb in the SAME")
    print("  column. A k-mer model that does not clear it is reporting")
    print("  assembly provenance, not sequence content.")
    print("  meta+kmer vs metadata is the nested test: if adding 2,080")
    print("  k-mer features to 6 metadata features does not raise the")
    print("  AUC, the sequence carries no information the metadata")
    print("  lacks. Exp 1 reference: 6-mer 0.788 on random folds,")
    print("  composition 0.556, and ~0.45 once lab+lineage were held out.")

    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        res.to_csv(args.out / "auc_by_model_scheme.csv", index=False)
        piv.round(4).to_csv(args.out / "auc_table.csv")
        print(f"\n  wrote results to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
