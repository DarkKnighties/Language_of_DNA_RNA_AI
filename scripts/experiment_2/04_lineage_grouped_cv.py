"""
Experiment 2 - Step 04: Lineage-grouped and within-lineage cross-validation
===========================================================================

Question
    Does the 6-mer HP/NHP signal survive when related genomes (by lineage,
    and by lineage + project together) are never split across train and
    validation? And is there signal INSIDE a single phylogroup?

Same model as Experiment 1 and step 02 (StandardScaler + LogisticRegression,
liblinear, default C, equal weight per genome, genome score = mean window
score). Training genomes only (80), because only they have features.

Grouped schemes (StratifiedGroupKFold, 5 folds, repeated with seeds)
    G0_project            group = BioProject              (= step 02 B1, reference)
    G1_cluster99          group = Mash cluster at ~99% ANI
    G2_phylogroup         group = Clermont phylogroup
    G3_project_or_cluster group = connected components of
                                  "same project OR same 99% cluster"
                                  (strictest: neither lab nor close kin leaks)

Within-phylogroup tests (only phylogroups with >= MIN_PER_CLASS of each class
among training genomes), grouped by BioProject inside the phylogroup:
    W_<phylogroup>        HP vs NHP using only genomes of that phylogroup

Optional label-permutation null (--null-perms N): shuffles genome labels and
re-runs a scheme, to show what AUC "no signal" gives under that exact fold
structure (grouped CV can sit below 0.5 by chance).

Inputs
    data/processed/experiment_1/train/kmer_features_k6_ml_ready.csv
    data/metadata/ecoli/experiment_1/train_manifest.csv
    analysis/experiment_2/lineage/lineage_table.csv   (from step 03)

Outputs (analysis/experiment_2/lineage_cv/)
    grouped_cv_results.csv        scheme x seed AUC
    within_phylogroup_results.csv per phylogroup x seed AUC
    null_results.csv              (if --null-perms > 0)
    fold_composition.csv          HP/NHP/groups per validation fold
    genome_predictions.csv        out-of-fold genome scores
    summary.csv
    lineage_cv_report.md

Run from the repository root:
    python scripts/experiment_2/04_lineage_grouped_cv.py
    python scripts/experiment_2/04_lineage_grouped_cv.py --repeats 5
    python scripts/experiment_2/04_lineage_grouped_cv.py --null-perms 10 --null-scheme G3_project_or_cluster

Runtime guide: one grouped scheme x one seed ~ 2 min on a laptop.
"""

import argparse
import os
import time
import warnings

import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

# --------------------------------------------------
# Configuration
# --------------------------------------------------

FEATURES = "data/processed/experiment_1/train/kmer_features_k6_ml_ready.csv"
MANIFEST = "data/metadata/ecoli/experiment_1/train_manifest.csv"
LINEAGE = "analysis/experiment_2/lineage/lineage_table.csv"
OUTPUT_DIR = "analysis/experiment_2/lineage_cv"

RANDOM_STATE = 42
N_SPLITS = 5
MIN_PER_CLASS = 6          # within-phylogroup test needs this many HP and NHP
UNTYPED = {"U", "cryptic", "EC_control_fail", "error", "unknown"}

parser = argparse.ArgumentParser()
parser.add_argument("--repeats", type=int, default=3)
parser.add_argument("--null-perms", type=int, default=0,
                    help="Label permutations for the null distribution (0 = skip).")
parser.add_argument("--null-scheme", default="G3_project_or_cluster")
parser.add_argument("--skip-within", action="store_true")
parser.add_argument("--schemes", default="",
                    help="Comma-separated subset of schemes to run (default: all).")
parser.add_argument("--random-purge-control", type=int, default=0,
                    help="For purged schemes (G4/G5): also run N draws where the SAME number of "
                         "HP and NHP genomes is removed from training at random. Separates "
                         "'the removed relatives carried the signal' from 'less training data'.")
args = parser.parse_args()

os.makedirs(OUTPUT_DIR, exist_ok=True)
seeds = [RANDOM_STATE + i for i in range(args.repeats)]


# --------------------------------------------------
# Load
# --------------------------------------------------

if not os.path.exists(LINEAGE):
    raise SystemExit(f"Missing {LINEAGE}. Run step 03 first.")

lineage = pd.read_csv(LINEAGE)
manifest = pd.read_csv(MANIFEST)

feat = pd.read_csv(FEATURES)
kcols = [c for c in feat.columns if c.startswith("kmer_")]
X = feat[kcols].to_numpy(dtype=np.float32)
win_g = feat["sample_id"].to_numpy()
win_label = feat["pathogenicity_label"].to_numpy()
print(f"6-mer: {len(feat)} windows, {len(set(win_g))} genomes, {len(kcols)} features", flush=True)

genomes = (pd.DataFrame({"sample_id": win_g, "label": win_label})
           .drop_duplicates("sample_id")
           .merge(lineage[["sample_id", "project", "phylogroup", "clu_99"]],
                  on="sample_id", how="left", validate="one_to_one")
           .reset_index(drop=True))
if genomes[["project", "phylogroup", "clu_99"]].isna().any().any():
    raise SystemExit("Some training genomes are missing from lineage_table.csv.")

# Untyped genomes become their own phylogroup group (never pooled together).
genomes["phylogroup_group"] = np.where(genomes["phylogroup"].isin(UNTYPED),
                                       "untyped_" + genomes["sample_id"],
                                       genomes["phylogroup"])

# Connected components: same project OR same 99% cluster.
n = len(genomes)
proj = genomes["project"].to_numpy()
clu = genomes["clu_99"].to_numpy()
adj = (proj[:, None] == proj[None, :]) | (clu[:, None] == clu[None, :])
_, comp = connected_components(adj, directed=False)
genomes["component"] = [f"comp_{c}" for c in comp]

GROUPINGS = {
    "G0_project": "project",
    "G1_cluster99": "clu_99",
    "G2_phylogroup": "phylogroup_group",
    "G3_project_or_cluster": "component",
}

print("\nGroups per scheme (training genomes):")
for scheme, col in GROUPINGS.items():
    sizes = genomes[col].value_counts()
    mixed = genomes.groupby(col)["label"].nunique().gt(1).sum()
    print(f"  {scheme:24s} {len(sizes):3d} groups, largest {sizes.iloc[0]:2d} genomes, "
          f"{mixed} groups contain both classes")
comp_sizes = genomes["component"].value_counts()
print(f"  Largest G3 component: {comp_sizes.iloc[0]} genomes "
      f"({genomes[genomes.component == comp_sizes.index[0]]['label'].value_counts().to_dict()})")


# --------------------------------------------------
# Core
# --------------------------------------------------

def make_model():
    return Pipeline([("scaler", StandardScaler()),
                     ("classifier", LogisticRegression(solver="liblinear", max_iter=2000,
                                                       random_state=RANDOM_STATE))])


def grouped_folds(sub, ycol, groupcol, seed, n_splits):
    sgkf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    gfold = {}
    for f, (_, vi) in enumerate(sgkf.split(sub["sample_id"], sub[ycol], sub[groupcol])):
        for s in sub["sample_id"].iloc[vi]:
            gfold[s] = f
    spans = sub.assign(fold=sub["sample_id"].map(gfold)).groupby(groupcol)["fold"].nunique()
    if (spans > 1).any():
        raise RuntimeError("A group was split across folds.")
    return gfold


def run_cv(y_by_genome, gfold, purge=None):
    """purge: optional dict fold -> set of genomes removed from TRAINING for that fold."""
    keep = np.isin(win_g, list(gfold))
    Xk, g = X[keep], win_g[keep]
    y = np.array([y_by_genome[s] for s in g])
    fold_w = np.array([gfold[s] for s in g])
    rows, skipped = [], 0
    for fold in sorted(set(gfold.values())):
        val, tr = fold_w == fold, fold_w != fold
        if purge is not None and purge.get(fold):
            tr &= ~np.isin(g, list(purge[fold]))
        if len(np.unique(y[tr])) < 2:
            skipped += 1
            continue
        counts = pd.Series(g[tr]).value_counts()
        w = np.array([1.0 / counts[s] for s in g[tr]])
        w *= len(w) / w.sum()
        m = make_model()
        m.fit(Xk[tr], y[tr], classifier__sample_weight=w)
        sc = m.predict_proba(Xk[val])[:, 1]
        agg = (pd.DataFrame({"sample_id": g[val], "score": sc, "y": y[val]})
               .groupby("sample_id").agg(score=("score", "mean"), y=("y", "first")))
        rows.append(agg.reset_index().assign(fold=fold, n_train_genomes=len(counts)))
    pred = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    return pred, skipped


def auc(pred):
    return roc_auc_score(pred["y"], pred["score"]) if len(pred) and pred["y"].nunique() == 2 else np.nan


def fold_aucs(pred):
    """AUC inside each validation fold (each fold has its own model, so its own
    calibration). Pooled AUC can be distorted when folds differ a lot in size
    and class balance; the mean of per-fold AUCs is not."""
    out = [auc(grp) for _, grp in pred.groupby("fold")]
    out = [a for a in out if not np.isnan(a)]
    return (float(np.mean(out)) if out else np.nan), len(out)


genomes["y"] = (genomes["label"] == "HP").astype(int)
y_true = dict(zip(genomes["sample_id"], genomes["y"]))


# --------------------------------------------------
# Grouped schemes
# --------------------------------------------------

# Purged schemes: validation folds come from one grouping; any training genome
# sharing the OTHER grouping with a validation genome is dropped from training.
# This blocks both lab and lineage leakage without the giant-component problem.
SCHEMES = [(s, c, None) for s, c in GROUPINGS.items()] + [
    ("G4_phylogroup_purge_project", "phylogroup_group", "project"),
    ("G5_project_purge_cluster99", "project", "clu_99"),
]


def make_purge(gfold, purge_col):
    lookup = dict(zip(genomes["sample_id"], genomes[purge_col]))
    purge = {}
    for f in set(gfold.values()):
        val_keys = {lookup[s] for s, ff in gfold.items() if ff == f}
        purge[f] = {s for s, ff in gfold.items() if ff != f and lookup[s] in val_keys}
    return purge


def random_matched_purge(gfold, purge, rng):
    """Same per-fold count of purged HP and NHP genomes, drawn at random
    from that fold's training genomes."""
    out = {}
    for f, removed in purge.items():
        train = [s for s, ff in gfold.items() if ff != f]
        new = set()
        for cls in (0, 1):
            k = sum(1 for s in removed if y_true[s] == cls)
            pool = [s for s in train if y_true[s] == cls]
            new |= set(rng.choice(pool, size=k, replace=False)) if k else set()
        out[f] = new
    return out


def train_composition(gfold, purge):
    """Training HP/NHP counts per fold after purging, as 'HP:NHP' strings."""
    parts = []
    for f in sorted(set(gfold.values())):
        tr = [s for s, ff in gfold.items() if ff != f and s not in (purge or {}).get(f, set())]
        hp = sum(y_true[s] for s in tr)
        parts.append(f"{hp}:{len(tr) - hp}")
    return " ".join(parts)


if args.schemes:
    wanted = set(args.schemes.split(","))
    unknown = wanted - {s for s, _, _ in SCHEMES}
    if unknown:
        raise SystemExit(f"Unknown schemes {unknown}; choose from {[s for s, _, _ in SCHEMES]}")
    SCHEMES = [t for t in SCHEMES if t[0] in wanted]

ctrl_rng = np.random.default_rng(RANDOM_STATE + 1000)
res_rows, fold_rows, preds = [], [], []
for scheme, col, purge_col in SCHEMES:
    for seed in seeds:
        t0 = time.time()
        gfold = grouped_folds(genomes, "y", col, seed, N_SPLITS)
        purge = make_purge(gfold, purge_col) if purge_col else None
        pred, skipped = run_cv(y_true, gfold, purge)
        a = auc(pred)
        mfa, n_fa = fold_aucs(pred)
        res_rows.append({"scheme": scheme, "seed": seed, "roc_auc": a,
                         "mean_fold_auc": mfa, "folds_with_auc": n_fa,
                         "genomes_scored": len(pred), "folds_skipped": skipped,
                         "genomes_purged_total": sum(len(v) for v in purge.values()) if purge else 0})
        pred = pred.merge(genomes[["sample_id", "project", "phylogroup", col]].rename(
            columns={col: "group"}) if col not in ("project", "phylogroup") else
            genomes[["sample_id", "project", "phylogroup"]].assign(group=genomes[col]),
            on="sample_id")
        preds.append(pred.assign(scheme=scheme, seed=seed))
        for f, grp in pred.groupby("fold"):
            fold_rows.append({"scheme": scheme, "seed": seed, "fold": f,
                              "n_genomes": len(grp), "n_HP": int(grp["y"].sum()),
                              "n_NHP": int((grp["y"] == 0).sum()),
                              "n_groups": grp["group"].nunique(),
                              "n_train_genomes": int(grp["n_train_genomes"].iloc[0]),
                              "fold_auc": auc(grp)})
        print(f"  {scheme:28s} seed {seed}: pooled AUC {a:.3f} | mean per-fold AUC {mfa:.3f} "
              f"({n_fa} folds)"
              f"{f' ({skipped} folds skipped)' if skipped else ''} ({time.time() - t0:.0f}s)",
              flush=True)
        if purge:
            print(f"      training HP:NHP per fold after purge: {train_composition(gfold, purge)}",
                  flush=True)
            for r in range(args.random_purge_control):
                t0 = time.time()
                rpurge = random_matched_purge(gfold, purge, ctrl_rng)
                rpred, rskip = run_cv(y_true, gfold, rpurge)
                ra, (rmfa, rnfa) = auc(rpred), fold_aucs(rpred)
                res_rows.append({"scheme": scheme + "_RANDOM_PURGE", "seed": seed, "roc_auc": ra,
                                 "mean_fold_auc": rmfa, "folds_with_auc": rnfa,
                                 "genomes_scored": len(rpred), "folds_skipped": rskip,
                                 "genomes_purged_total": sum(len(v) for v in rpurge.values())})
                print(f"      random-purge control {r}: pooled AUC {ra:.3f} | "
                      f"mean per-fold AUC {rmfa:.3f} ({time.time() - t0:.0f}s)", flush=True)


# --------------------------------------------------
# Within-phylogroup
# --------------------------------------------------

within_rows = []
if not args.skip_within:
    counts = genomes[~genomes["phylogroup"].isin(UNTYPED)].groupby(["phylogroup", "label"]).size().unstack(fill_value=0)
    eligible = counts[(counts.get("HP", 0) >= MIN_PER_CLASS) & (counts.get("NHP", 0) >= MIN_PER_CLASS)]
    print(f"\nWithin-phylogroup (train genomes, need >= {MIN_PER_CLASS} per class):")
    print(counts.to_string())
    for pg in eligible.index:
        sub = genomes[genomes["phylogroup"] == pg].reset_index(drop=True)
        n_proj_hp = sub[sub.y == 1]["project"].nunique()
        n_proj_nhp = sub[sub.y == 0]["project"].nunique()
        n_splits = min(N_SPLITS, n_proj_hp, n_proj_nhp)
        if n_splits < 2:
            print(f"  W_{pg}: skipped (too few projects per class)")
            continue
        for seed in seeds:
            t0 = time.time()
            gfold = grouped_folds(sub, "y", "project", seed, n_splits)
            pred, skipped = run_cv(y_true, gfold)
            a = auc(pred)
            within_rows.append({"test": f"W_{pg}", "seed": seed, "n_HP": int(sub.y.sum()),
                                "n_NHP": int((sub.y == 0).sum()),
                                "projects_HP": n_proj_hp, "projects_NHP": n_proj_nhp,
                                "n_splits": n_splits, "folds_skipped": skipped,
                                "roc_auc": a})
            print(f"  W_{pg} seed {seed}: AUC {a:.3f} ({time.time() - t0:.0f}s)", flush=True)


# --------------------------------------------------
# Optional null
# --------------------------------------------------

null_rows = []
if args.null_perms > 0:
    scheme_map = {sc: (c, pc) for sc, c, pc in SCHEMES}
    if args.null_scheme not in scheme_map:
        raise SystemExit(f"--null-scheme must be one of {list(scheme_map)}")
    col, purge_col = scheme_map[args.null_scheme]
    rng = np.random.default_rng(RANDOM_STATE)
    print(f"\nNull: {args.null_perms} label permutations under {args.null_scheme}")
    for i in range(args.null_perms):
        t0 = time.time()
        perm_y = genomes.assign(y=rng.permutation(genomes["y"].to_numpy()))
        gfold = grouped_folds(perm_y, "y", col, seeds[0], N_SPLITS)
        purge = make_purge(gfold, purge_col) if purge_col else None
        pred, _ = run_cv(dict(zip(perm_y["sample_id"], perm_y["y"])), gfold, purge)
        mfa, _ = fold_aucs(pred)
        null_rows.append({"scheme": args.null_scheme, "perm": i, "roc_auc": auc(pred),
                          "mean_fold_auc": mfa})
        print(f"  perm {i}: pooled AUC {auc(pred):.3f} | mean per-fold {mfa:.3f} "
              f"({time.time() - t0:.0f}s)", flush=True)


# --------------------------------------------------
# Save + report
# --------------------------------------------------

res = pd.DataFrame(res_rows)
within = pd.DataFrame(within_rows)
res.to_csv(os.path.join(OUTPUT_DIR, "grouped_cv_results.csv"), index=False)
within.to_csv(os.path.join(OUTPUT_DIR, "within_phylogroup_results.csv"), index=False)
pd.DataFrame(fold_rows).to_csv(os.path.join(OUTPUT_DIR, "fold_composition.csv"), index=False)
pd.concat(preds, ignore_index=True).to_csv(os.path.join(OUTPUT_DIR, "genome_predictions.csv"), index=False)

parts = [res.rename(columns={"scheme": "test"})[["test", "roc_auc"]],
         res.assign(test=res["scheme"] + " [per-fold]")[["test", "mean_fold_auc"]]
            .rename(columns={"mean_fold_auc": "roc_auc"})]
if len(within):
    parts.append(within[["test", "roc_auc"]])
if null_rows:
    null = pd.DataFrame(null_rows)
    null.to_csv(os.path.join(OUTPUT_DIR, "null_results.csv"), index=False)
    parts.append(null.assign(test="NULL_" + null["scheme"])[["test", "roc_auc"]])
    parts.append(null.assign(test="NULL_" + null["scheme"] + " [per-fold]")[["test", "mean_fold_auc"]]
                 .rename(columns={"mean_fold_auc": "roc_auc"}))
summary = (pd.concat(parts).groupby("test", sort=False)["roc_auc"]
           .agg(n="count", mean="mean", sd="std", min="min", max="max").reset_index())
summary.to_csv(os.path.join(OUTPUT_DIR, "summary.csv"), index=False)


def md(frame):
    cols = [str(c) for c in frame.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in frame.iterrows():
        out.append("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r) + " |")
    return "\n".join(out)


with open(os.path.join(OUTPUT_DIR, "lineage_cv_report.md"), "w") as fh:
    fh.write("\n".join([
        "# Experiment 2 — Step 04: Lineage-grouped CV", "",
        f"Seeds: {seeds}. 6-mer LR, 80 training genomes.", "",
        "## Summary (genome-level ROC-AUC)", "", md(summary), "",
        "- G0 should match step 02 B1 (~0.72).",
        "- G3 (project-or-cluster components) is unusable if one component holds most genomes.",
        "- G4/G5 are purged splits: validation by one grouping, and training genomes that share",
        "  the other grouping with any validation genome are removed. Strictest usable test.",
        "- `[per-fold]` rows average AUC inside each fold; pooled AUC can be distorted when folds",
        "  differ a lot in size and class balance (each fold has its own model).",
        "- W_* tests use one phylogroup only, grouped by project.",
        "",
    ]))

pd.set_option("display.width", 160)
print("\n=== SUMMARY (genome-level ROC-AUC) ===")
print(summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print(f"\nOutputs written to {OUTPUT_DIR}/")
