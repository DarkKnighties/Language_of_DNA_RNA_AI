"""
Experiment 4 - Step 08: can the models read DNA they have never seen? (brief Task 5)
===================================================================================

Question
    The real-vs-shuffled models were trained on 80 E. coli genomes and tested on 20
    other E. coli genomes. Is what they learned specific to E. coli, or general
    "grammar" of bacterial DNA? Score them, unchanged, on other species: close
    relatives (Salmonella, Klebsiella), distant Gram-positives (Bacillus,
    Staphylococcus) and genomes with very different GC content (Pseudomonas,
    Mycobacterium). Nothing is retrained.

Expectation if the models learned the reading-frame rhythm of genes (Experiment 3):
    transfer to any gene-dense bacterium, perhaps weaker when codon usage / GC differ.
Expectation if they learned E. coli-specific words (REP, tRNA arms): transfer
    mainly to close relatives.

Models scored
    CNN (Experiment 3), transformers (step 04, if present), and a 6-mer logistic
    regression fitted here on the E. coli ladder training windows (same as Experiment 3's
    6-mer LR, capped at 15,000 windows per class).

Inputs
    --fasta  genomes to test (any FASTA; download suggestions in docs/EXPERIMENT_4.md)
    data/processed/experiment_3/ladder/windows_L200.tsv.gz   (E. coli reference + LR training)
    analysis/experiment_3/cnn/models/cnn_L200_{task}.pt
    analysis/experiment_4/transformer/models/transformer_{nt,kmer}_L200_{task}.pt  (optional)

Outputs (analysis/experiment_4/unseen_genomes/)
    results.csv, transfer.png, report.md

Run from the repository root:
    python scripts/experiment_4/08_unseen_genomes.py --fasta data/genomes/other/*.fna
    python scripts/experiment_4/08_unseen_genomes.py --fasta a.fna b.fna --names Salmonella Bacillus --tasks penta
Runtime: ~5 min.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import MaxAbsScaler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lang_common import (ANALYSIS_DIR, AXIS, COLORS, EXP3_CNN_DIR, INK, INK2, LADDER_DIR, ORDER_NAMES,  # noqa: E402
                         RANDOM_STATE, SURFACE, encode, get_plt, klet_shuffle, md_table, read_fasta, sample_windows,
                         style_ax, torch_models, window_kmer_matrix)

parser = argparse.ArgumentParser()
parser.add_argument("--fasta", nargs="+", required=True)
parser.add_argument("--names", nargs="*", default=None)
parser.add_argument("--tasks", nargs="+", default=["tetra", "penta"])
parser.add_argument("--windows", type=int, default=300, help="Windows per genome.")
parser.add_argument("--length", type=int, default=200)
parser.add_argument("--transformer-dir", default=os.path.join(ANALYSIS_DIR, "transformer"),
                    help="Folder with models/transformer_*.pt (e.g. analysis/experiment_4/transformer_fixed).")
parser.add_argument("--out-dir", default=os.path.join(ANALYSIS_DIR, "unseen_genomes"))
args = parser.parse_args()
os.makedirs(args.out_dir, exist_ok=True)
plt = get_plt()
rng = np.random.default_rng(RANDOM_STATE)
L = args.length
order_of = {v: k for k, v in ORDER_NAMES.items()}
names = args.names if args.names and len(args.names) == len(args.fasta) else \
    [os.path.basename(f).split(".")[0] for f in args.fasta]

torch, nn, one_hot, SeqCNN, SeqTransformer = torch_models()
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def predict(m, codes, batch=1024):
    m.eval()
    out = []
    with torch.no_grad():
        for s in range(0, len(codes), batch):
            cb = codes[s:s + batch]
            x, xr = one_hot(cb).to(device), one_hot(cb, np.ones(len(cb), bool)).to(device)
            out.append(((torch.sigmoid(m(x)) + torch.sigmoid(m(xr))) / 2).cpu().numpy())
    return np.concatenate(out)


# genomes to test: real windows + shuffles
print("Sampling windows ...", flush=True)
genomes = {}
for name, path in zip(names, args.fasta):
    contigs = list(read_fasta(path))
    wins = [w for _, _, w in sample_windows(contigs, L, args.windows, rng)]
    acgt = sum(sum(s.count(b) for b in "ACGT") for _, s in contigs)
    gc = sum(s.count("G") + s.count("C") for _, s in contigs) / max(acgt, 1)
    genomes[name] = {"real": wins, "gc": gc, "length": acgt,
                     **{t: [klet_shuffle(w, order_of[t], rng) for w in wins] for t in args.tasks}}
    print(f"  {name}: {acgt:,} bp, GC {gc:.1%}, {len(wins)} windows", flush=True)

ladder = pd.read_csv(os.path.join(LADDER_DIR, f"windows_L{L}.tsv.gz"), sep="\t",
                     usecols=["sample_id", "split", "kind", "seq"])
ecoli_test = ladder[ladder["split"] == "test"]
gc_ecoli = float(np.mean([(s.count("G") + s.count("C")) / L for s in ecoli_test.loc[ecoli_test.kind == "real", "seq"].head(2000)]))

rows = []
for task in args.tasks:
    models = {}
    cp = os.path.join(EXP3_CNN_DIR, "models", f"cnn_L{L}_{task}.pt")
    if os.path.exists(cp):
        m = SeqCNN().to(device)
        m.load_state_dict(torch.load(cp, map_location=device))
        models["CNN"] = lambda codes, m=m: predict(m, codes)
    for tok in ["kmer", "nt", "conv"]:
        tp = os.path.join(args.transformer_dir, "models", f"transformer_{tok}_L{L}_{task}.pt")
        if os.path.exists(tp):
            m = SeqTransformer(L, token=tok, k=6).to(device)
            m.load_state_dict(torch.load(tp, map_location=device))
            models[f"transformer ({tok})"] = lambda codes, m=m: predict(m, codes)
    tr = ladder[(ladder["split"] == "train") & ladder["kind"].isin(["real", task])]
    tr = pd.concat([tr[tr.kind == c].sample(min(15000, (tr.kind == c).sum()), random_state=RANDOM_STATE)
                    for c in ["real", task]])
    Xtr, _ = window_kmer_matrix(encode(tr["seq"].tolist()), 6, canonical=True, sparse=True)
    lr = make_pipeline(MaxAbsScaler(), LogisticRegression(C=1.0, max_iter=3000)).fit(Xtr, (tr.kind == "real").to_numpy())
    models["6-mer LR"] = lambda codes: lr.predict_proba(window_kmer_matrix(codes, 6, canonical=True, sparse=True)[0])[:, 1]

    sets = {"E. coli (20 test genomes)": (ecoli_test.loc[ecoli_test.kind == "real", "seq"].tolist(),
                                          ecoli_test.loc[ecoli_test.kind == task, "seq"].tolist(), gc_ecoli)}
    for name, d in genomes.items():
        sets[name] = (d["real"], d[task], d["gc"])
    for sname, (real, shuf, gc) in sets.items():
        if not real or not shuf:
            continue
        codes = encode(real + shuf)
        y = np.r_[np.ones(len(real)), np.zeros(len(shuf))]
        for mname, f in models.items():
            auc = roc_auc_score(y, f(codes))
            rows.append({"task": f"real_vs_{task}", "genome": sname, "gc": gc, "model": mname, "auc": auc,
                         "windows": len(real)})
            print(f"  {task:6s} {sname:28s} {mname:20s} AUC {auc:.3f}", flush=True)

res = pd.DataFrame(rows)
res.to_csv(os.path.join(args.out_dir, "results.csv"), index=False)

tasks = sorted(res["task"].unique())
fig, axes = plt.subplots(1, len(tasks), figsize=(6.5 * len(tasks), 4.4), facecolor=SURFACE, squeeze=False, sharey=True)
for ax, t in zip(axes[0], tasks):
    style_ax(ax)
    d = res[res.task == t]
    gorder = d.drop_duplicates("genome").sort_values("gc")["genome"].tolist()
    x = np.arange(len(gorder))
    for i, mname in enumerate(sorted(d["model"].unique())):
        v = d[d.model == mname].set_index("genome").reindex(gorder)["auc"]
        ax.plot(x, v, marker="os^D"[i % 4], color=COLORS[i], label=mname, linestyle="-", alpha=0.85)
    ax.axhline(0.5, color=AXIS, linestyle="--", linewidth=1)
    gcs = d.drop_duplicates("genome").set_index("genome").loc[gorder, "gc"]
    ax.set_xticks(x)
    ax.set_xticklabels([f"{gname}\nGC {gcv:.0%}" for gname, gcv in zip(gorder, gcs)], rotation=30, ha="right", fontsize=8)
    ax.set_title(t.replace("real_vs_", "real vs ") + f" ({L} bp), genomes ordered by GC", color=INK, fontsize=10, loc="left")
axes[0][0].set_ylabel("ROC-AUC (no retraining)", color=INK2)
axes[0][0].legend(frameon=False, fontsize=8, labelcolor=INK2)
fig.suptitle("Models trained on E. coli, tested on other species", color=INK, fontsize=11, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(os.path.join(args.out_dir, "transfer.png"), dpi=150, facecolor=SURFACE)
plt.close(fig)

def _flat(p):
    p = p.copy()
    p.columns = [f"{t.replace('real_vs_', '')}: {m}" for t, m in p.columns]
    return p.reset_index()


with open(os.path.join(args.out_dir, "report.md"), "w") as fh:
    fh.write("\n".join(["# Experiment 4 - Step 08: transfer to unseen species", "",
                        md_table(_flat(res.pivot_table(index=["genome", "gc"], columns=["task", "model"], values="auc"))),
                        "", "Figure: `transfer.png`.", ""]))
print(f"\nOutputs written to {args.out_dir}/")
