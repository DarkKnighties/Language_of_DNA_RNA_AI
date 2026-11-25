"""
Experiment 2 - Step 02: Project detection and leave-project-out test
====================================================================

Question
    How much of Experiment 1's ~0.79 AUC comes from the model recognising
    which BioProject (lab / platform / assembly pipeline) a genome came from?

Two parts, both on the 80 training genomes, same model as Experiment 1
(StandardScaler + LogisticRegression, liblinear, default C, equal weight per
genome, genome score = mean of its window scores).

Part A - Batch fingerprint (label-free)
    Within ONE class only, can the features tell one project from the rest
    of that class? The pathogenicity label is constant inside each test,
    so any signal here is project/batch signal, not pathogenicity.
        A1  NHP: PRJNA624897 (Santa Clara, MiSeq+MinION, Unicycler) vs other NHP
        A2  NHP: PRJNA607650 (NextSeq, ABySS, high-N)               vs other NHP
        A3  HP : PRJNA836696                                         vs other HP
    Genome-level stratified K-fold, repeated. AUC ~0.5 = no fingerprint.

Part B - Leave-project-out HP vs NHP
    B0  Experiment 1 folds (random genome split)  - reference, should be ~0.79
    B1  StratifiedGroupKFold grouped by BioProject, repeated with different
        seeds. No project is ever in both train and validation, so the model
        cannot use project identity.
    If B1 stays near B0, the signal generalises across projects.
    If B1 falls toward 0.5, most of B0 was batch.

Inputs
    data/processed/experiment_1/train/kmer_features_k6_ml_ready.csv
    data/processed/experiment_1/train/composition_features.csv
    data/metadata/ecoli/experiment_1/train_manifest.csv
    data/metadata/ecoli/experiment_1/cv_folds.csv

Outputs (analysis/experiment_2/project_detection/)
    partA_batch_fingerprint.csv       per test x representation x repeat AUC
    partB_leave_project_out.csv       per scheme x representation x repeat AUC
    partB_genome_predictions.csv      out-of-fold genome scores
    partB_fold_composition.csv        HP/NHP/project counts per validation fold
    summary.csv                       mean / sd / min / max AUC per test
    project_detection_report.md

Run from the repository root:
    python scripts/experiment_2/02_project_detection_test.py
    python scripts/experiment_2/02_project_detection_test.py --repeats 10
    python scripts/experiment_2/02_project_detection_test.py --skip-composition
"""

import argparse
import os
import time
import warnings

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

# --------------------------------------------------
# Configuration
# --------------------------------------------------

DATA_DIR = "data/processed/experiment_1/train"
MANIFEST = "data/metadata/ecoli/experiment_1/train_manifest.csv"
FOLD_FILE = "data/metadata/ecoli/experiment_1/cv_folds.csv"
OUTPUT_DIR = "analysis/experiment_2/project_detection"

RANDOM_STATE = 42
N_SPLITS = 5

COMPOSITION_COLUMNS = ["A_freq", "C_freq", "G_freq", "T_freq", "ambiguous_fraction"]

PART_A_TESTS = [
    # (test name, class to keep, target project)
    ("A1_NHP_PRJNA624897_vs_otherNHP", "NHP", "PRJNA624897"),
    ("A2_NHP_PRJNA607650_vs_otherNHP", "NHP", "PRJNA607650"),
    ("A3_HP_PRJNA836696_vs_otherHP", "HP", "PRJNA836696"),
]

parser = argparse.ArgumentParser()
parser.add_argument("--repeats", type=int, default=5,
                    help="Repeats of each CV scheme with different seeds (default 5).")
parser.add_argument("--skip-composition", action="store_true",
                    help="Only run the 6-mer representation.")
args = parser.parse_args()

os.makedirs(OUTPUT_DIR, exist_ok=True)


# --------------------------------------------------
# Load data
# --------------------------------------------------

manifest = pd.read_csv(MANIFEST)
project_map = dict(zip(manifest["sample_id"],
                       manifest["bioproject_accession"].fillna("unknown")))
# A genome with no BioProject becomes its own group, never merged with others.
project_map = {s: (p if p != "unknown" else f"unknown_{s}") for s, p in project_map.items()}

folds = pd.read_csv(FOLD_FILE)
fold_col = [c for c in folds.columns if "fold" in c.lower()]
if len(fold_col) != 1:
    raise ValueError(f"Expected one fold column, found: {fold_col}")
exp1_fold_map = dict(zip(folds["sample_id"], folds[fold_col[0]].astype(int)))


def load_representation(name):
    if name == "6-mer":
        df = pd.read_csv(os.path.join(DATA_DIR, "kmer_features_k6_ml_ready.csv"))
        cols = [c for c in df.columns if c.startswith("kmer_")]
    else:
        df = pd.read_csv(os.path.join(DATA_DIR, "composition_features.csv"))
        cols = COMPOSITION_COLUMNS
        missing = set(cols) - set(df.columns)
        if missing:
            raise ValueError(f"composition_features.csv missing {missing}")
    X = df[cols].to_numpy(dtype=np.float32)
    genomes = df["sample_id"].to_numpy()
    labels = df["pathogenicity_label"].to_numpy()
    unknown = set(genomes) - set(project_map)
    if unknown:
        raise ValueError(f"{len(unknown)} genomes missing from manifest, e.g. {list(unknown)[:3]}")
    print(f"{name}: {len(df)} windows, {len(set(genomes))} genomes, {len(cols)} features",
          flush=True)
    return X, genomes, labels


# --------------------------------------------------
# Core: fit on windows, score genomes
# --------------------------------------------------

def make_model():
    return Pipeline([
        ("scaler", StandardScaler()),
        ("classifier", LogisticRegression(solver="liblinear", max_iter=2000,
                                          random_state=RANDOM_STATE)),
    ])


def run_cv(X, window_genomes, window_y, genome_fold):
    """
    window_y     : 0/1 target per window
    genome_fold  : dict genome -> fold id (only genomes in this dict are used)
    Returns DataFrame of out-of-fold genome scores.
    """
    keep = np.isin(window_genomes, list(genome_fold))
    X, g, y = X[keep], window_genomes[keep], window_y[keep]
    fold_of_window = np.array([genome_fold[s] for s in g])

    rows = []
    for fold in sorted(set(genome_fold.values())):
        val = fold_of_window == fold
        tr = ~val
        if len(np.unique(y[tr])) < 2:
            raise ValueError(f"Fold {fold}: training set has one class only.")

        counts = pd.Series(g[tr]).value_counts()
        w = np.array([1.0 / counts[s] for s in g[tr]])
        w *= len(w) / w.sum()

        model = make_model()
        model.fit(X[tr], y[tr], classifier__sample_weight=w)
        scores = model.predict_proba(X[val])[:, 1]

        agg = (pd.DataFrame({"sample_id": g[val], "score": scores, "y": y[val]})
               .groupby("sample_id").agg(score=("score", "mean"), y=("y", "first")))
        agg["fold"] = fold
        rows.append(agg.reset_index())
    return pd.concat(rows, ignore_index=True)


def safe_auc(pred):
    if pred["y"].nunique() < 2:
        return np.nan
    return roc_auc_score(pred["y"], pred["score"])


# --------------------------------------------------
# Run
# --------------------------------------------------

representations = ["6-mer"] if args.skip_composition else ["6-mer", "composition"]
seeds = [RANDOM_STATE + i for i in range(args.repeats)]

partA_rows, partB_rows, partB_preds, fold_comp_rows = [], [], [], []

for rep in representations:
    print(f"\n{'=' * 55}\nREPRESENTATION: {rep}\n{'=' * 55}", flush=True)
    X, win_g, win_label = load_representation(rep)

    genome_df = (pd.DataFrame({"sample_id": win_g, "label": win_label})
                 .drop_duplicates("sample_id").reset_index(drop=True))
    genome_df["project"] = genome_df["sample_id"].map(project_map)

    # ---------------- Part A ----------------
    for test_name, cls, target in PART_A_TESTS:
        sub = genome_df[genome_df["label"] == cls].reset_index(drop=True)
        target_y = (sub["project"] == target).astype(int).to_numpy()
        n_pos = int(target_y.sum())
        if n_pos < 2 or n_pos == len(sub):
            print(f"  {test_name}: skipped ({n_pos} genomes in target project)")
            continue
        n_splits = min(N_SPLITS, n_pos, len(sub) - n_pos)

        y_by_genome = dict(zip(sub["sample_id"], target_y))
        win_y = np.array([y_by_genome.get(s, 0) for s in win_g])

        for seed in seeds:
            t0 = time.time()
            skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
            gfold = {}
            for f, (_, val_idx) in enumerate(skf.split(sub["sample_id"], target_y)):
                for s in sub["sample_id"].iloc[val_idx]:
                    gfold[s] = f
            pred = run_cv(X, win_g, win_y, gfold)
            auc = safe_auc(pred)
            partA_rows.append({"test": test_name, "representation": rep, "seed": seed,
                               "class": cls, "target_project": target,
                               "n_target": n_pos, "n_other": len(sub) - n_pos,
                               "n_splits": n_splits, "roc_auc": auc})
            print(f"  {test_name} seed {seed}: AUC {auc:.3f} ({time.time() - t0:.0f}s)",
                  flush=True)

    # ---------------- Part B ----------------
    y_win = (win_label == "HP").astype(int)
    y_genome = (genome_df["label"] == "HP").astype(int).to_numpy()

    schemes = [("B0_exp1_random_folds", None)]
    schemes += [("B1_leave_project_out", s) for s in seeds]

    for scheme, seed in schemes:
        t0 = time.time()
        if seed is None:
            gfold = {s: exp1_fold_map[s] for s in genome_df["sample_id"]}
        else:
            sgkf = StratifiedGroupKFold(n_splits=N_SPLITS, shuffle=True, random_state=seed)
            gfold = {}
            for f, (_, val_idx) in enumerate(
                    sgkf.split(genome_df["sample_id"], y_genome, genome_df["project"])):
                for s in genome_df["sample_id"].iloc[val_idx]:
                    gfold[s] = f

        # sanity: under leave-project-out, no project spans folds
        if seed is not None:
            spans = genome_df.assign(fold=genome_df["sample_id"].map(gfold)) \
                             .groupby("project")["fold"].nunique()
            if (spans > 1).any():
                raise RuntimeError("A project was split across folds.")

        pred = run_cv(X, win_g, y_win, gfold)
        pred["project"] = pred["sample_id"].map(project_map)
        auc = safe_auc(pred)
        partB_rows.append({"scheme": scheme, "representation": rep,
                           "seed": seed if seed is not None else "exp1",
                           "roc_auc": auc, "genomes": len(pred)})
        partB_preds.append(pred.assign(scheme=scheme, representation=rep,
                                       seed=seed if seed is not None else "exp1"))

        if rep == representations[0]:
            for f, grp in pred.groupby("fold"):
                fold_comp_rows.append({
                    "scheme": scheme, "seed": seed if seed is not None else "exp1",
                    "fold": f, "n_genomes": len(grp),
                    "n_HP": int(grp["y"].sum()), "n_NHP": int((grp["y"] == 0).sum()),
                    "n_projects": grp["project"].nunique(),
                    "largest_project": grp["project"].value_counts().idxmax(),
                    "largest_project_n": int(grp["project"].value_counts().max()),
                })
        print(f"  {scheme} seed {seed}: AUC {auc:.3f} ({time.time() - t0:.0f}s)", flush=True)


# --------------------------------------------------
# Save
# --------------------------------------------------

partA = pd.DataFrame(partA_rows)
partB = pd.DataFrame(partB_rows)
partA.to_csv(os.path.join(OUTPUT_DIR, "partA_batch_fingerprint.csv"), index=False)
partB.to_csv(os.path.join(OUTPUT_DIR, "partB_leave_project_out.csv"), index=False)
pd.concat(partB_preds, ignore_index=True).to_csv(
    os.path.join(OUTPUT_DIR, "partB_genome_predictions.csv"), index=False)
pd.DataFrame(fold_comp_rows).to_csv(
    os.path.join(OUTPUT_DIR, "partB_fold_composition.csv"), index=False)


def summarise(frame, key):
    return (frame.groupby([key, "representation"])["roc_auc"]
            .agg(n="count", mean="mean", sd="std", min="min", max="max")
            .reset_index().rename(columns={key: "test"}))


summary = pd.concat([summarise(partA, "test"), summarise(partB, "scheme")],
                    ignore_index=True)
summary.to_csv(os.path.join(OUTPUT_DIR, "summary.csv"), index=False)


def md_table(frame):
    cols = list(frame.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in frame.iterrows():
        out.append("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v)
                                      for v in r) + " |")
    return "\n".join(out)


report = [
    "# Experiment 2 — Step 02: Project detection test",
    "",
    f"Repeats per scheme: {args.repeats}. Model: StandardScaler + LogisticRegression "
    "(liblinear, default C), equal weight per genome, genome score = mean window score.",
    "",
    "## Summary (genome-level ROC-AUC)",
    "",
    md_table(summary),
    "",
    "## How to read this",
    "",
    "- **Part A** tests are label-free (one class only). AUC well above 0.5 means "
    "the features carry a project/batch fingerprint.",
    "- **B0** reproduces Experiment 1's folds. **B1** holds out whole BioProjects. "
    "The drop from B0 to B1 is the part of the Experiment 1 result that depended on "
    "seeing other genomes from the same project.",
    "- B1 folds are uneven (PRJNA624897 lands in one fold). See "
    "`partB_fold_composition.csv`.",
    "",
]
with open(os.path.join(OUTPUT_DIR, "project_detection_report.md"), "w") as fh:
    fh.write("\n".join(report))

pd.set_option("display.width", 160)
print("\n=== SUMMARY (genome-level ROC-AUC) ===")
print(summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print(f"\nOutputs written to {OUTPUT_DIR}/")