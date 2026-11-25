#!/usr/bin/env python3
"""
Experiment 5, step 09 - near-identical genomes and fold contamination.

Experiment 1 found three genome pairs at Mash d < 0.001 whose IDs gave no
hint of the relationship, one of them straddling the train/test split.
Colibacillosis outbreaks are clonal at flock level, so the avian cohort
is if anything more exposed. If clonal isolates sit on both sides of a
fold boundary, every AUC in Experiment 5 is optimistic.

ST-grouping should mostly handle this, since near-identical genomes
almost always share a sequence type. The exposure is the 30 cohort
genomes with no ST, which 06/08 placed in singleton groups: if two of
those are clonal they will straddle folds.

This answers three questions:
  1. How many near-identical pairs exist, and at what distance?
  2. Do they share an ST (so ST-grouping separates them) or not?
  3. Under the ACTUAL ST-grouped splits used in steps 06 and 08, does
     any near-identical pair land in different folds?

Question 3 is the one that matters. If the answer is zero pairs, the
clonality gap is closed and no re-run is needed.

Requires mash (2.x) on PATH - the same tool Experiment 2 step 03 used.

Usage:
    python scripts/experiment_5/09_mash_clonality.py
    python scripts/experiment_5/09_mash_clonality.py \\
        --manifest data/metadata/avian/avian_manifest_ready.csv \\
        --out analysis/experiment_5/mash_all

Sketches are cached; re-runs skip straight to the analysis.
"""

import argparse
import shutil
import subprocess
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

MANIFEST = Path("data/metadata/avian/avian_manifest_uk_ready.csv")
OUT = Path("analysis/experiment_5/mash")
POSITIVE = "Infection"
THRESHOLDS = [0.0001, 0.0005, 0.001, 0.005, 0.01]
CLUSTER_AT = 0.001          # ~99.9% ANI, Experiment 1's "near-identical"
SEEDS = (0, 1, 2)


def run_mash(fastas, out_dir, k=21, s=10000, threads=4):
    """Sketch everything into one file, then all-vs-all distances."""
    sketch = out_dir / "cohort.msh"
    dist_tsv = out_dir / "mash_dist.tsv"

    if dist_tsv.exists():
        print(f"  using cached {dist_tsv}")
        return dist_tsv

    listing = out_dir / "fasta_list.txt"
    listing.write_text("\n".join(str(p) for p in fastas) + "\n")

    if not sketch.exists():
        print(f"  sketching {len(fastas)} genomes (k={k}, s={s})...")
        subprocess.run(
            ["mash", "sketch", "-k", str(k), "-s", str(s),
             "-p", str(threads), "-l", str(listing),
             "-o", str(sketch.with_suffix(""))],
            check=True, capture_output=True)
    else:
        print(f"  using cached {sketch}")

    print("  computing all-vs-all distances...")
    with open(dist_tsv, "w") as fh:
        subprocess.run(["mash", "dist", "-p", str(threads),
                        str(sketch), str(sketch)],
                       check=True, stdout=fh)
    return dist_tsv


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path, default=MANIFEST)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--cluster-at", type=float, default=CLUSTER_AT)
    ap.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
    args = ap.parse_args()

    if shutil.which("mash") is None:
        print("mash not found on PATH.")
        print("  conda install -c bioconda mash -y")
        return 1

    man = pd.read_csv(args.manifest)
    man = man[man["fasta_exists"]].reset_index(drop=True)
    print(f"{len(man)} genomes from {args.manifest.name}")

    args.out.mkdir(parents=True, exist_ok=True)
    fastas = [Path(p).resolve() for p in man["fasta_path"]]
    missing = [p for p in fastas if not p.is_file()]
    if missing:
        print(f"  {len(missing)} FASTA files missing, e.g. {missing[0]}")
        return 1

    dist_tsv = run_mash(fastas, args.out, threads=args.threads)

    # ---- load distances -------------------------------------------------
    d = pd.read_csv(dist_tsv, sep="\t", header=None,
                    names=["ref", "qry", "dist", "p", "shared"])
    path_to_sid = {str(Path(p).resolve()): s
                   for p, s in zip(man["fasta_path"], man["sample_id"])}
    d["a"] = d["ref"].map(path_to_sid)
    d["b"] = d["qry"].map(path_to_sid)
    d = d[d["a"].notna() & d["b"].notna()]
    d = d[d["a"] < d["b"]]          # one row per unordered pair
    print(f"  {len(d):,} unique pairs")

    meta = man.set_index("sample_id")
    st = pd.to_numeric(meta["st"], errors="coerce")
    groups_map = {s: (f"ST{int(v)}" if not np.isnan(v) else f"unk_{i}")
                  for i, (s, v) in enumerate(zip(meta.index, st))}

    # ---- 1. how many close pairs ---------------------------------------
    print("\n" + "=" * 72)
    print("1. CLOSE PAIRS BY DISTANCE THRESHOLD")
    print("=" * 72)
    print(f"  {'Mash d <':>10} {'pairs':>8} {'genomes':>9} "
          f"{'same ST':>9} {'same label':>11}")
    for t in THRESHOLDS:
        sub = d[d["dist"] < t]
        if sub.empty:
            print(f"  {t:>10} {0:>8} {0:>9} {'-':>9} {'-':>11}")
            continue
        gen = set(sub["a"]) | set(sub["b"])
        same_st = sum(groups_map[r.a] == groups_map[r.b]
                      for r in sub.itertuples())
        same_lab = sum(meta.loc[r.a, "pathogenicity_label"]
                       == meta.loc[r.b, "pathogenicity_label"]
                       for r in sub.itertuples())
        print(f"  {t:>10} {len(sub):>8} {len(gen):>9} "
              f"{same_st:>9} {same_lab:>11}")

    close = d[d["dist"] < args.cluster_at].copy()
    print(f"\n  Experiment 1 reference: 3 pairs at d < 0.001 among 100 "
          f"genomes,\n  one of them straddling the train/test split.")

    # ---- 2. the pairs themselves ---------------------------------------
    if not close.empty:
        print("\n" + "=" * 72)
        print(f"2. PAIRS AT d < {args.cluster_at}")
        print("=" * 72)
        print(f"  {'a':<12} {'b':<12} {'dist':>9} {'ST a':>8} {'ST b':>8} "
              f"{'label a':<14} {'label b':<14}")
        for r in close.sort_values("dist").itertuples():
            la = meta.loc[r.a, "pathogenicity_label"]
            lb = meta.loc[r.b, "pathogenicity_label"]
            flag = "" if groups_map[r.a] == groups_map[r.b] else "  <-- DIFFERENT ST"
            print(f"  {r.a:<12} {r.b:<12} {r.dist:>9.6f} "
                  f"{groups_map[r.a]:>8} {groups_map[r.b]:>8} "
                  f"{la:<14} {lb:<14}{flag}")

    # ---- 3. do any straddle the ACTUAL folds? --------------------------
    print("\n" + "=" * 72)
    print("3. DO CLOSE PAIRS STRADDLE THE ST-GROUPED FOLDS? (the one that matters)")
    print("=" * 72)
    y = (man["pathogenicity_label"] == POSITIVE).astype(int).to_numpy()
    groups = np.array([groups_map[s] for s in man["sample_id"]])
    sid_to_idx = {s: i for i, s in enumerate(man["sample_id"])}

    total_straddles = 0
    for seed in args.seeds:
        sgk = StratifiedGroupKFold(5, shuffle=True, random_state=seed)
        fold_of = np.empty(len(man), dtype=int)
        for f, (_, te) in enumerate(sgk.split(np.zeros(len(y)), y, groups)):
            fold_of[te] = f
        n_strad = 0
        for r in close.itertuples():
            if fold_of[sid_to_idx[r.a]] != fold_of[sid_to_idx[r.b]]:
                n_strad += 1
                print(f"    seed {seed}: {r.a} (fold "
                      f"{fold_of[sid_to_idx[r.a]]}) / {r.b} (fold "
                      f"{fold_of[sid_to_idx[r.b]]})  d={r.dist:.6f}")
        total_straddles += n_strad
        print(f"  seed {seed}: {n_strad} of {len(close)} close pairs "
              f"straddle folds")

    # ---- 4. cluster structure ------------------------------------------
    print("\n" + "=" * 72)
    print(f"4. CLUSTERS AT d < {args.cluster_at} (single linkage)")
    print("=" * 72)
    parent = {s: s for s in man["sample_id"]}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for r in close.itertuples():
        ra, rb = find(r.a), find(r.b)
        if ra != rb:
            parent[ra] = rb

    clusters = {}
    for s in man["sample_id"]:
        clusters.setdefault(find(s), []).append(s)
    sizes = sorted((len(v) for v in clusters.values()), reverse=True)
    multi = [v for v in clusters.values() if len(v) > 1]
    print(f"  {len(clusters)} clusters over {len(man)} genomes "
          f"({sum(1 for s in sizes if s == 1)} singletons)")
    if multi:
        print(f"  largest cluster: {sizes[0]} genomes")
        mixed = sum(
            1 for v in multi
            if meta.loc[v, "pathogenicity_label"].nunique() > 1)
        print(f"  multi-genome clusters: {len(multi)}, "
              f"{mixed} containing both labels")

    man_out = man[["sample_id", "genome_id", "pathogenicity_label", "st",
                   "phylogroup"]].copy()
    man_out["mash_cluster"] = [find(s) for s in man["sample_id"]]
    man_out.to_csv(args.out / "mash_clusters.csv", index=False)
    close.sort_values("dist").to_csv(args.out / "close_pairs.csv",
                                     index=False)

    # ---- verdict --------------------------------------------------------
    print("\n" + "=" * 72)
    print("VERDICT")
    print("=" * 72)
    if close.empty:
        print("  No pairs below the threshold. Clonality gap closed;")
        print("  no re-run needed. Report the check and the thresholds.")
    elif total_straddles == 0:
        print(f"  {len(close)} close pairs exist, but NONE straddle the")
        print("  ST-grouped folds in any seed - ST-grouping already")
        print("  separates them. The Experiment 5 AUCs are not inflated")
        print("  by clonality. Report this; no re-run needed.")
    else:
        print(f"  {total_straddles} straddling instances across "
              f"{len(args.seeds)} seeds.")
        print("  The ST-grouped AUCs are optimistic. Re-run the key")
        print("  comparison grouped by mash_cluster instead of ST, WITH")
        print("  the random-purge control (Experiment 2 step 04 showed")
        print("  that removing genomes costs AUC on its own, so a")
        print("  targeted grouping must be compared against removing the")
        print("  same number at random).")
        print(f"  mash_clusters.csv is written and ready to use as the")
        print("  grouping column.")
    print(f"\n  wrote {args.out}/mash_clusters.csv and close_pairs.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
