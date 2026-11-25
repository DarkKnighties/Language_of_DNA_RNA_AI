"""
Experiment 4 - Step 06: visualising the sequence space (brief Task 2 and "learned space")
=========================================================================================

Questions
    A. Disease: when each genome becomes one vector (6-mer frequencies, TF-IDF of
       8-mers, mean word2vec), do HP and NHP genomes form separate clusters
       without any training? Or do genomes cluster by laboratory (BioProject)
       and lineage (phylogroup) instead?
    B. Real vs shuffled: in which space do real and 5-let-shuffled windows separate:
       the input k-mer space, the word2vec space, or the space the CNN and
       transformer learned?

Methods
    PCA (linear), t-SNE and UMAP (non-linear; UMAP only if umap-learn is installed).
    Pictures can mislead, so every space is also scored: for each point, the share of
    its k nearest neighbours (in the full space, before projection) that share its
    label / project / phylogroup, divided by the share expected by chance
    (lift 1 = no clustering). Fixed seeds.

Inputs
    data/processed/experiment_4/genome_kmer_counts.npz, w2v_genome_k6.kv     (steps 01, 03)
    data/processed/experiment_3/ladder/windows_L200.tsv.gz
    analysis/experiment_3/cnn/models/cnn_L200_{task}.pt                      (Experiment 3)
    analysis/experiment_4/transformer/models/transformer_kmer_L200_{task}.pt (step 04, optional)

Outputs (analysis/experiment_4/space/)
    disease_space_{rep}.png       PCA by label, PCA by project, t-SNE/UMAP by label and by phylogroup
    disease_neighbours.csv        neighbour agreement and lift per representation x attribute
    shuffle_space_{task}.png      rows = space (6-mer, word2vec, CNN, transformer), columns = PCA / UMAP or t-SNE
    shuffle_neighbours.csv
    report.md

Run from the repository root:
    python scripts/experiment_4/06_visualize_space.py
    python scripts/experiment_4/06_visualize_space.py --shuffle-tasks penta tetra --points 3000
Runtime: ~5 min.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.feature_extraction.text import TfidfTransformer
from sklearn.manifold import TSNE
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lang_common import (ANALYSIS_DIR, COLORS, CORPUS_DIR, EXP3_CNN_DIR, INK, INK2, LADDER_DIR, MUTED,  # noqa: E402
                         RANDOM_STATE, SURFACE, canonical_map, encode, get_plt, kmer_index, load_genome_table,
                         md_table, style_ax, torch_models, window_kmer_matrix)

try:
    import umap
except ImportError:
    umap = None

parser = argparse.ArgumentParser()
parser.add_argument("--shuffle-tasks", nargs="+", default=["penta"])
parser.add_argument("--length", type=int, default=200)
parser.add_argument("--points", type=int, default=2000, help="Windows per class for the shuffle maps.")
parser.add_argument("--neighbours", type=int, default=5)
parser.add_argument("--transformer-dir", default=os.path.join(ANALYSIS_DIR, "transformer"),
                    help="Folder with models/transformer_*.pt (e.g. analysis/experiment_4/transformer_fixed).")
parser.add_argument("--out-dir", default=os.path.join(ANALYSIS_DIR, "space"))
args = parser.parse_args()
os.makedirs(args.out_dir, exist_ok=True)
plt = get_plt()
rng = np.random.default_rng(RANDOM_STATE)


def embed2d(X, method, n):
    if method == "PCA":
        return PCA(2, random_state=RANDOM_STATE).fit_transform(X)
    if method == "UMAP" and umap is not None:
        return umap.UMAP(n_neighbors=min(15, n - 1), random_state=RANDOM_STATE).fit_transform(X)
    perp = max(5, min(30, (n - 1) // 4))
    Xp = PCA(min(50, X.shape[1], n), random_state=RANDOM_STATE).fit_transform(X) if X.shape[1] > 50 else X
    return TSNE(2, perplexity=perp, init="pca", random_state=RANDOM_STATE).fit_transform(Xp)


NONLIN = "UMAP" if umap is not None else "t-SNE"


def neighbour_lift(X, labels, k):
    """Mean share of k nearest neighbours with the same label, and that share divided by chance."""
    labels = np.asarray(labels)
    k = min(k, len(labels) - 1)
    nn = NearestNeighbors(n_neighbors=k + 1).fit(X)
    idx = nn.kneighbors(X, return_distance=False)[:, 1:]
    same = (labels[idx] == labels[:, None]).mean()
    vals, cnt = np.unique(labels, return_counts=True)
    # chance: probability a random OTHER point shares the label
    chance = float(np.sum(cnt * (cnt - 1)) / (len(labels) * (len(labels) - 1)))
    return float(same), chance, float(same / chance) if chance > 0 else np.nan


def scatter(ax, P, labels, title, palette=None, max_legend=9, size=14):
    style_ax(ax, grid_axis=None)
    labels = np.asarray(labels).astype(str)
    uniq, cnt = np.unique(labels, return_counts=True)
    order = uniq[np.argsort(-cnt)]
    shown = list(order[:max_legend - 1]) if len(order) > max_legend else list(order)
    for i, u in enumerate(order):
        m = labels == u
        col = (palette or {}).get(u, COLORS[i % len(COLORS)] if u in shown else "#c9c8c0")
        ax.scatter(P[m, 0], P[m, 1], s=size, color=col, alpha=0.8, linewidths=0,
                   label=u if u in shown else None)
    if len(order) > len(shown):
        ax.scatter([], [], color="#c9c8c0", s=size, label=f"{len(order) - len(shown)} others")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(title, color=INK, fontsize=9, loc="left")
    ax.legend(frameon=False, fontsize=6.5, labelcolor=INK2, loc="best", markerscale=1.2)


report = ["# Experiment 4 - Step 06: the sequence space", "",
          f"Neighbour agreement uses k = {args.neighbours} nearest neighbours in the full (standardised) space. "
          "Lift = agreement / chance; 1 means no clustering by that attribute.", ""]


# --------------------------------------------------
# A. Disease: one vector per genome
# --------------------------------------------------

npz = os.path.join(CORPUS_DIR, "genome_kmer_counts.npz")
if os.path.exists(npz):
    print("A. Genome space (HP vs NHP) ...", flush=True)
    Z = np.load(npz, allow_pickle=True)
    ids = list(Z["sample_ids"])
    g = load_genome_table().set_index("sample_id").loc[ids].reset_index()
    reps = {}
    canon6, cols6 = canonical_map(6)
    c6 = Z["counts_k6"].astype(float)
    m6 = np.zeros((len(ids), len(cols6)))
    remap = np.full(4096, -1)
    remap[cols6] = np.arange(len(cols6))
    np.add.at(m6.T, remap[canon6], c6.T)
    reps["6-mer frequencies"] = m6 / m6.sum(axis=1, keepdims=True)
    if "counts_k8" in Z.files:
        canon8, cols8 = canonical_map(8)
        c8 = Z["counts_k8"].astype(float)
        m8 = np.zeros((len(ids), len(cols8)))
        remap8 = np.full(4 ** 8, -1)
        remap8[cols8] = np.arange(len(cols8))
        np.add.at(m8.T, remap8[canon8], c8.T)
        reps["TF-IDF of 8-mers"] = TfidfTransformer().fit_transform(m8).toarray()
    kv_path = os.path.join(CORPUS_DIR, "w2v_genome_k6.kv")
    if os.path.exists(kv_path):
        from gensim.models import KeyedVectors
        kv = KeyedVectors.load(kv_path)
        E = np.zeros((4096, kv.vector_size))
        for w in kv.index_to_key:
            E[kmer_index(w)] = kv[w]
        reps["mean word2vec (6-mers)"] = (c6 @ E) / c6.sum(axis=1, keepdims=True)

    rows = []
    attrs = {"label (HP/NHP)": g["label"], "project": g["project"], "phylogroup": g["phylogroup"]}
    for name, X in reps.items():
        Xs = StandardScaler().fit_transform(X)
        Xs = PCA(min(30, len(ids) - 1), random_state=RANDOM_STATE).fit_transform(Xs)
        for a, lab in attrs.items():
            same, chance, lift = neighbour_lift(Xs, lab, args.neighbours)
            rows.append({"representation": name, "attribute": a, "neighbour_agreement": same,
                         "chance": chance, "lift": lift})
        P = embed2d(Xs, "PCA", len(ids))
        Q = embed2d(Xs, NONLIN, len(ids))
        fig, axes = plt.subplots(1, 4, figsize=(17, 4.2), facecolor=SURFACE)
        pal = {"HP": COLORS[1], "NHP": COLORS[0]}
        scatter(axes[0], P, g["label"], "PCA - HP / NHP", pal, size=22)
        scatter(axes[1], P, g["project"], "PCA - BioProject (lab)", size=22)
        scatter(axes[2], Q, g["label"], f"{NONLIN} - HP / NHP", pal, size=22)
        scatter(axes[3], Q, g["phylogroup"], f"{NONLIN} - phylogroup (lineage)", size=22)
        fig.suptitle(f"Genomes as vectors: {name}", color=INK, fontsize=11, x=0.01, ha="left")
        fig.tight_layout(rect=(0, 0, 1, 0.93))
        fig.savefig(os.path.join(args.out_dir, f"disease_space_{name.split(' (')[0].replace(' ', '_').replace('-', '')}.png"),
                    dpi=150, facecolor=SURFACE)
        plt.close(fig)
    dn = pd.DataFrame(rows)
    dn.to_csv(os.path.join(args.out_dir, "disease_neighbours.csv"), index=False)
    report += ["## A. Genome space: what do genomes cluster by?", "",
               md_table(dn.pivot(index="representation", columns="attribute", values="lift").reset_index()), "",
               "Raw agreement and chance levels: `disease_neighbours.csv`.", ""]
    print(dn.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
else:
    print(f"A. skipped: {npz} not found (step 01).")


# --------------------------------------------------
# B. Real vs shuffled windows
# --------------------------------------------------

path = os.path.join(LADDER_DIR, f"windows_L{args.length}.tsv.gz")
if os.path.exists(path):
    print("\nB. Window space (real vs shuffled) ...", flush=True)
    torch, nn, one_hot, SeqCNN, SeqTransformer = torch_models()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    df = pd.read_csv(path, sep="\t", usecols=["sample_id", "split", "window_id", "kind", "seq"])
    df = df[df["split"] == "test"]
    sh_rows = []

    def learned(model, codes, batch=1024):
        model.eval()
        out = []
        with torch.no_grad():
            for s in range(0, len(codes), batch):
                out.append(model.embed(one_hot(codes[s:s + batch]).to(device)).cpu().numpy())
        return np.concatenate(out)

    for task in args.shuffle_tasks:
        d = df[df["kind"].isin(["real", task])]
        if not (d["kind"] == task).any():
            continue
        # each window contributes EITHER its real or its shuffled version, never both:
        # a shuffle is a near-copy of its source in k-mer space and would sit next to it
        wid = d["window_id"].unique()
        wid = rng.permutation(wid)[:2 * args.points]
        half = len(wid) // 2
        pick = {**{w: "real" for w in wid[:half]}, **{w: task for w in wid[half:]}}
        d = d[d["window_id"].map(pick) == d["kind"]]
        codes = encode(d["seq"].tolist())
        lab = np.where(d["kind"] == "real", "real", f"{task} shuffle")
        spaces = {}
        X6, _ = window_kmer_matrix(codes, 6, canonical=True, sparse=False)
        spaces["input: 6-mer counts"] = X6
        kv_path = os.path.join(CORPUS_DIR, "w2v_genome_k6.kv")
        if os.path.exists(kv_path):
            from gensim.models import KeyedVectors
            kv = KeyedVectors.load(kv_path)
            E = np.zeros((4096, kv.vector_size), dtype=np.float32)
            for w in kv.index_to_key:
                E[kmer_index(w)] = kv[w]
            Xs, _ = window_kmer_matrix(codes, 6, canonical=False, sparse=True)
            spaces["mean word2vec (6-mers)"] = np.asarray(Xs @ E) / np.asarray(Xs.sum(axis=1))
        cnn_p = os.path.join(EXP3_CNN_DIR, "models", f"cnn_L{args.length}_{task}.pt")
        if os.path.exists(cnn_p):
            m = SeqCNN().to(device)
            m.load_state_dict(torch.load(cnn_p, map_location=device))
            spaces["learned: CNN"] = learned(m, codes)
        for tok in ["kmer", "nt", "conv"]:
            tp = os.path.join(args.transformer_dir, "models", f"transformer_{tok}_L{args.length}_{task}.pt")
            if os.path.exists(tp):
                m = SeqTransformer(args.length, token=tok, k=6).to(device)
                m.load_state_dict(torch.load(tp, map_location=device))
                spaces[f"learned: transformer ({tok})"] = learned(m, codes)

        fig, axes = plt.subplots(len(spaces), 2, figsize=(9, 3.6 * len(spaces)), facecolor=SURFACE, squeeze=False)
        pal = {"real": COLORS[0], f"{task} shuffle": COLORS[1]}
        for row, (name, X) in enumerate(spaces.items()):
            Xs = StandardScaler().fit_transform(X)
            if Xs.shape[1] > 50:
                Xs = PCA(50, random_state=RANDOM_STATE).fit_transform(Xs)
            same, chance, lift = neighbour_lift(Xs, lab, args.neighbours)
            sh_rows.append({"task": f"real_vs_{task}", "space": name, "dims": X.shape[1],
                            "neighbour_agreement": same, "chance": chance})
            scatter(axes[row][0], embed2d(Xs, "PCA", len(lab)), lab, f"{name} - PCA", pal, size=5)
            scatter(axes[row][1], embed2d(Xs, NONLIN, len(lab)), lab,
                    f"{name} - {NONLIN} (neighbours agree {same:.0%})", pal, size=5)
        fig.suptitle(f"Real vs {task}-shuffled {args.length} bp windows from the 20 test genomes",
                     color=INK, fontsize=11, x=0.01, ha="left")
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        fig.savefig(os.path.join(args.out_dir, f"shuffle_space_{task}.png"), dpi=130, facecolor=SURFACE)
        plt.close(fig)
    sn = pd.DataFrame(sh_rows)
    sn.to_csv(os.path.join(args.out_dir, "shuffle_neighbours.csv"), index=False)
    report += ["## B. Window space: where do real and shuffled windows separate?", "",
               "Neighbour agreement 0.5 = the space does not separate real from shuffled.", "",
               md_table(sn), ""]
    print(sn.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
else:
    print(f"B. skipped: {path} not found.")

report += ["Figures: `disease_space_*.png`, `shuffle_space_*.png`. " +
           ("" if umap else "umap-learn not installed: t-SNE used instead (pip install umap-learn)."), ""]
with open(os.path.join(args.out_dir, "report.md"), "w") as fh:
    fh.write("\n".join(report))
print(f"\nOutputs written to {args.out_dir}/")
