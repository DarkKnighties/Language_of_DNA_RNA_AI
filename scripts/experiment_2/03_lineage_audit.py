"""
Experiment 2 - Step 03: Lineage audit (label-blind typing, then compare to label)
=================================================================================

Question
    How strongly is HP/NHP tied to E. coli lineage in this dataset, and how
    well does plain whole-genome similarity predict the label on its own?

Steps
    1. Phylogroup typing with EzClermont (in-silico Clermont PCR) per genome.
    2. Mash sketches (k=21) -> all-vs-all distance matrix (100 x 100).
    3. Average-linkage clustering at several Mash-distance cut-offs
       (~ANI 99.5 / 99 / 98 / 97 %). Clustering never sees the labels.
    4. Label-vs-lineage tables: phylogroup, Achtman ST, each cluster level.
       Same purity / Cramer's V / permutation statistics as step 01.
    5. Similarity-only baseline: k-nearest-neighbour on Mash distance,
       leave-one-out. Run twice:
         - all neighbours allowed
         - same-BioProject neighbours excluded (comparable to step 02 B1)
       If this alone reaches ~0.7+ AUC, lineage can explain the 6-mer result.

Inputs
    data/metadata/ecoli/ecoli_100_manifest.csv
    data/processed/experiment_1/{train,test}/window_inventory_by_genome.csv
    (fasta_path column, relative to repo root)

Requires on PATH: mash (2.x), ezclermont (0.7.0)

Outputs (analysis/experiment_2/lineage/)
    phylogroups.csv                 sample_id, phylogroup
    mash_distance_matrix.csv        100 x 100
    lineage_table.csv               per genome: label, project, ST, phylogroup, clusters
    lineage_association.csv         per lineage field: purity, Cramer's V, permutation p
    contingency_<field>.csv         HP/NHP counts per level
    phylogroup_by_project.csv       phylogroup x top projects
    knn_similarity_baseline.csv     LOO kNN AUC on Mash distance
    dendrogram.png                  (if matplotlib is available)
    lineage_report.md

Run from the repository root:
    python scripts/experiment_2/03_lineage_audit.py
    python scripts/experiment_2/03_lineage_audit.py --threads 4
    python scripts/experiment_2/03_lineage_audit.py --force   # redo typing/sketching

Typing and sketching results are cached in the output folder; reruns skip them.
"""

import argparse
import os
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import chi2_contingency
from sklearn.metrics import roc_auc_score

# --------------------------------------------------
# Configuration
# --------------------------------------------------

MANIFEST = "data/metadata/ecoli/ecoli_100_manifest.csv"
INVENTORY_DIR = "data/processed/experiment_1"
SPLITS = ["train", "test"]
OUTPUT_DIR = "analysis/experiment_2/lineage"

MASH_K = 21
MASH_SKETCH = 10000

# Mash distance cut-offs (Mash distance ~ 1 - ANI)
CLUSTER_CUTOFFS = {"clu_995": 0.005, "clu_99": 0.01, "clu_98": 0.02, "clu_97": 0.03}

KNN_K = [1, 3, 5]
N_PERMUTATIONS = 5000
RANDOM_STATE = 42

parser = argparse.ArgumentParser()
parser.add_argument("--threads", type=int, default=2)
parser.add_argument("--force", action="store_true",
                    help="Re-run EzClermont and Mash even if cached outputs exist.")
args = parser.parse_args()

os.makedirs(OUTPUT_DIR, exist_ok=True)
rng = np.random.default_rng(RANDOM_STATE)

for tool in ["mash", "ezclermont"]:
    if shutil.which(tool) is None:
        sys.exit(f"ERROR: '{tool}' not found on PATH.")


# --------------------------------------------------
# Load genome list
# --------------------------------------------------

manifest = pd.read_csv(MANIFEST).rename(columns={"midsem_id": "sample_id",
                                                 "pathogenicity_label": "label"})
inv = pd.concat(
    [pd.read_csv(os.path.join(INVENTORY_DIR, s, "window_inventory_by_genome.csv")).assign(split=s)
     for s in SPLITS],
    ignore_index=True,
)[["sample_id", "split", "fasta_path"]]

genomes = manifest[["sample_id", "label", "bioproject_accession", "mlst"]].merge(
    inv, on="sample_id", how="inner", validate="one_to_one")
genomes["project"] = genomes["bioproject_accession"].fillna("unknown")
genomes = genomes.sort_values("sample_id").reset_index(drop=True)

missing = [p for p in genomes["fasta_path"] if not os.path.exists(p)]
if missing:
    sys.exit(f"ERROR: {len(missing)} FASTA files missing, e.g. {missing[:2]}")
print(f"Genomes: {len(genomes)} (HP {int((genomes.label == 'HP').sum())}, "
      f"NHP {int((genomes.label == 'NHP').sum())})", flush=True)


def achtman_st(raw):
    import re
    if pd.isna(raw):
        return "unknown"
    m = re.search(r"Escherichia_coli_1\.(\d+)", str(raw))
    return f"ST{m.group(1)}" if m else "unknown"


genomes["mlst_st"] = genomes["mlst"].map(achtman_st)


# --------------------------------------------------
# 1. Phylogroups (EzClermont)
# --------------------------------------------------

phylo_file = os.path.join(OUTPUT_DIR, "phylogroups.csv")
if os.path.exists(phylo_file) and not args.force:
    phylo = pd.read_csv(phylo_file)
    print(f"Phylogroups: loaded cache ({len(phylo)})", flush=True)
else:
    from concurrent.futures import ThreadPoolExecutor, as_completed

    def type_one(sample_id, path):
        res = subprocess.run(["ezclermont", "-e", sample_id, path],
                             capture_output=True, text=True)
        line = res.stdout.strip().splitlines()[-1] if res.stdout.strip() else ""
        parts = line.split("\t")
        return sample_id, (parts[1] if len(parts) == 2 else "error")

    print(f"EzClermont: typing {len(genomes)} genomes with {args.threads} workers...",
          flush=True)
    rows = []
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        futures = [pool.submit(type_one, s, p)
                   for s, p in zip(genomes["sample_id"], genomes["fasta_path"])]
        for n, fut in enumerate(as_completed(futures), 1):
            sample_id, group = fut.result()
            rows.append({"sample_id": sample_id, "phylogroup": group})
            print(f"  [{n:3d}/{len(genomes)}] {sample_id}: {group}", flush=True)
    phylo = pd.DataFrame(rows).sort_values("sample_id")
    phylo.to_csv(phylo_file, index=False)

genomes = genomes.merge(phylo, on="sample_id", how="left")


# --------------------------------------------------
# 2. Mash distances
# --------------------------------------------------

dist_file = os.path.join(OUTPUT_DIR, "mash_distance_matrix.csv")
if os.path.exists(dist_file) and not args.force:
    D = pd.read_csv(dist_file, index_col=0)
    print("Mash: loaded cached distance matrix", flush=True)
else:
    sketch_prefix = os.path.join(OUTPUT_DIR, "genomes_k21")
    list_file = os.path.join(OUTPUT_DIR, "fasta_list.txt")
    with open(list_file, "w") as fh:
        fh.write("\n".join(genomes["fasta_path"]) + "\n")
    print("Mash: sketching...", flush=True)
    subprocess.run(["mash", "sketch", "-k", str(MASH_K), "-s", str(MASH_SKETCH),
                    "-p", str(args.threads), "-o", sketch_prefix, "-l", list_file],
                   check=True, capture_output=True)
    print("Mash: all-vs-all distances...", flush=True)
    res = subprocess.run(["mash", "dist", "-p", str(args.threads),
                          sketch_prefix + ".msh", sketch_prefix + ".msh"],
                         check=True, capture_output=True, text=True)
    path_to_id = dict(zip(genomes["fasta_path"], genomes["sample_id"]))
    recs = []
    for line in res.stdout.strip().splitlines():
        ref, qry, d, _p, _shared = line.split("\t")
        recs.append((path_to_id[ref], path_to_id[qry], float(d)))
    D = (pd.DataFrame(recs, columns=["a", "b", "d"])
         .pivot(index="a", columns="b", values="d"))
    D.to_csv(dist_file)

ids = genomes["sample_id"].tolist()
D = D.loc[ids, ids]
Dm = D.to_numpy()
Dm = (Dm + Dm.T) / 2
np.fill_diagonal(Dm, 0.0)
off = Dm[np.triu_indices(len(ids), 1)]
print(f"Mash distance: min {off.min():.4f}, median {np.median(off):.4f}, max {off.max():.4f}")


# --------------------------------------------------
# 3. Label-blind clustering
# --------------------------------------------------

Z = linkage(squareform(Dm, checks=False), method="average")
for name, cut in CLUSTER_CUTOFFS.items():
    genomes[name] = [f"{name}_{c}" for c in fcluster(Z, t=cut, criterion="distance")]

genomes.drop(columns=["mlst", "bioproject_accession"]).to_csv(
    os.path.join(OUTPUT_DIR, "lineage_table.csv"), index=False)


# --------------------------------------------------
# 4. Label vs lineage
# --------------------------------------------------

y = (genomes["label"] == "HP").to_numpy()


def chi2_fast(codes, n_levels, labels):
    hp = np.bincount(codes[labels], minlength=n_levels).astype(float)
    tot = np.bincount(codes, minlength=n_levels).astype(float)
    nhp = tot - hp
    n, n_hp = tot.sum(), hp.sum()
    if n_levels < 2 or n_hp in (0, n):
        return 0.0
    e_hp, e_nhp = tot * n_hp / n, tot * (n - n_hp) / n
    ok = tot > 0
    return float((((hp - e_hp) ** 2 / e_hp)[ok]).sum() + (((nhp - e_nhp) ** 2 / e_nhp)[ok]).sum())


LINEAGE_FIELDS = ["phylogroup", "mlst_st"] + list(CLUSTER_CUTOFFS)
assoc_rows = []
for field in LINEAGE_FIELDS:
    levels = genomes[field].astype(str)
    ct = pd.crosstab(levels, genomes["label"]).reindex(columns=["HP", "NHP"], fill_value=0)
    ct["total"] = ct.sum(axis=1)
    ct = ct.sort_values("total", ascending=False)
    ct.to_csv(os.path.join(OUTPUT_DIR, f"contingency_{field}.csv"))

    known = ct.drop(index=["unknown", "error"], errors="ignore")
    multi = known[known["total"] >= 2]
    pure_multi = multi[(multi["HP"] == 0) | (multi["NHP"] == 0)]
    mixed = known[(known["HP"] > 0) & (known["NHP"] > 0)]

    codes, uniq = pd.factorize(levels)
    obs = chi2_fast(codes, len(uniq), y)
    perm = np.array([chi2_fast(codes, len(uniq), rng.permutation(y))
                     for _ in range(N_PERMUTATIONS)])
    tab = ct[["HP", "NHP"]]
    v = (np.sqrt(chi2_contingency(tab, correction=False)[0] / (tab.to_numpy().sum() * (min(tab.shape) - 1)))
         if min(tab.shape) > 1 else np.nan)

    assoc_rows.append({
        "field": field,
        "n_levels": len(known),
        "singleton_levels": int((known["total"] == 1).sum()),
        "mixed_levels": len(mixed),
        "genomes_in_mixed_levels": int(mixed["total"].sum()),
        "genomes_in_pure_levels_2plus": int(pure_multi["total"].sum()),
        "cramers_v": float(v),
        "permutation_p": (np.sum(perm >= obs) + 1) / (N_PERMUTATIONS + 1),
    })

assoc = pd.DataFrame(assoc_rows)
assoc.to_csv(os.path.join(OUTPUT_DIR, "lineage_association.csv"), index=False)

top_projects = genomes["project"].value_counts().head(8).index
pg_proj = pd.crosstab(genomes["phylogroup"],
                      genomes["project"].where(genomes["project"].isin(top_projects), "other"))
pg_proj.to_csv(os.path.join(OUTPUT_DIR, "phylogroup_by_project.csv"))


# --------------------------------------------------
# 5. Similarity-only baseline: LOO kNN on Mash distance
# --------------------------------------------------

projects = genomes["project"].to_numpy()
splits = genomes["split"].to_numpy()


def knn_scores(k, exclude_same_project, subset):
    """Score = fraction of HP among the k nearest allowed neighbours (LOO)."""
    idx = np.where(subset)[0]
    scores = []
    for i in idx:
        allowed = subset.copy()
        allowed[i] = False
        if exclude_same_project:
            allowed &= projects != projects[i]
        cand = np.where(allowed)[0]
        nn = cand[np.argsort(Dm[i, cand], kind="stable")[:k]]
        scores.append(y[nn].mean())
    return y[idx], np.array(scores)


knn_rows = []
for subset_name, subset in [("all_100", np.ones(len(ids), bool)),
                            ("train_80", splits == "train")]:
    for excl in [False, True]:
        for k in KNN_K:
            yt, sc = knn_scores(k, excl, subset)
            knn_rows.append({
                "genomes": subset_name,
                "same_project_neighbours": "excluded" if excl else "allowed",
                "k": k,
                "roc_auc": roc_auc_score(yt, sc),
                "accuracy_at_0.5": float(((sc > 0.5) == yt).mean()),
            })
knn = pd.DataFrame(knn_rows)
knn.to_csv(os.path.join(OUTPUT_DIR, "knn_similarity_baseline.csv"), index=False)


# --------------------------------------------------
# Dendrogram (optional)
# --------------------------------------------------

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.cluster.hierarchy import dendrogram

    fig, ax = plt.subplots(figsize=(10, 16))
    labels_txt = [f"{s} {l} {p} {g}" for s, l, p, g in
                  zip(genomes["sample_id"], genomes["label"],
                      genomes["project"], genomes["phylogroup"])]
    dn = dendrogram(Z, labels=labels_txt, orientation="left", ax=ax,
                    color_threshold=CLUSTER_CUTOFFS["clu_98"], leaf_font_size=7)
    for t in ax.get_yticklabels():
        t.set_color("#b2182b" if " HP " in t.get_text() else "#2166ac")
    ax.set_xlabel("Mash distance (average linkage)")
    ax.set_title("E. coli genomes - label-blind clustering\nred = HP, blue = NHP")
    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_DIR, "dendrogram.png"), dpi=150)
    plt.close(fig)
except ImportError:
    print("matplotlib not available; skipping dendrogram.")


# --------------------------------------------------
# Report
# --------------------------------------------------

def md(frame):
    cols = [str(c) for c in frame.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in frame.iterrows():
        out.append("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v)
                                      for v in r) + " |")
    return "\n".join(out)


pg_ct = pd.read_csv(os.path.join(OUTPUT_DIR, "contingency_phylogroup.csv"))
report = [
    "# Experiment 2 — Step 03: Lineage audit", "",
    f"Mash k={MASH_K}, sketch {MASH_SKETCH}. Average-linkage cut-offs: {CLUSTER_CUTOFFS}.", "",
    "## Phylogroup vs label", "", md(pg_ct), "",
    "## Association with label", "", md(assoc), "",
    "## Phylogroup by project", "", md(pg_proj.reset_index()), "",
    "## Similarity-only kNN baseline (leave-one-out)", "", md(knn), "",
    "Compare `train_80`, same-project excluded, against step 02 B1 (6-mer, leave-project-out, 0.722).",
    "",
]
with open(os.path.join(OUTPUT_DIR, "lineage_report.md"), "w") as fh:
    fh.write("\n".join(report))

pd.set_option("display.width", 160)
print("\n=== Phylogroup vs label ===")
print(pg_ct.to_string(index=False))
print("\n=== Association with label ===")
print(assoc.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print("\n=== Phylogroup by project (top 8) ===")
print(pg_proj.to_string())
print("\n=== kNN on Mash distance (LOO) ===")
print(knn.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print(f"\nOutputs written to {OUTPUT_DIR}/")
