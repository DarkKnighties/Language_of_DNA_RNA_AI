"""
Experiment 4 - Step 04: a small transformer on real vs shuffled DNA (brief Task 4)
=================================================================================

Question
    The brief asks to compare simple models with neural networks or transformers.
    Experiment 3 trained a CNN. Does a transformer - the architecture behind
    language models - read DNA better, worse or the same?
    Two tokenisations are compared because they give the model very different
    starting points: in quick synthetic tests the nucleotide-token transformer
    stayed at chance for several epochs while 6-mer tokens learned at once. If
    that holds on real genomes, it is itself a result about inductive bias.

Models (fixed hyper-parameters, not tuned on test genomes)
    nt   : one token per nucleotide (vocabulary 4)
    kmer : one token per overlapping 6-mer (vocabulary 4,096), as in DNABERT
    Both: learned positional embeddings, 4 encoder layers, width 64, 4 heads,
    feed-forward 128, pre-norm, dropout 0.1, mean + max pooling, linear head.
    ~0.15 M parameters (nt) / ~0.41 M (kmer, mostly the 4,096-word embedding table);
    the CNN has ~0.08 M.
    Training: AdamW 1e-3 with linear warm-up over the first epoch, weight decay 0.01,
    batch 256, up to 30 epochs, early stopping
    (patience 5) on validation AUC, gradient clipping 1.0, random reverse-complement
    augmentation, prediction averaged over both strands - same protocol as the CNN.

Splits (identical to Experiment 3 step 03)
    80 training genomes -> 70 fit + 10 validation (same random draw, seed 42)
    20 test genomes     -> scored once. 95% CI: bootstrap over test genomes.

Inputs
    data/processed/experiment_3/ladder/windows_L{L}.tsv.gz
    analysis/experiment_3/cnn/results.csv              (CNN reference, optional)
    analysis/experiment_3/kmer_ladder/results.csv      (6-mer LR reference, optional)

Outputs (analysis/experiment_4/transformer/)
    results.csv, history.csv, predictions_{token}_L{L}_{task}.csv,
    models/transformer_{token}_L{L}_{task}.pt, transformer_vs_cnn.png, report.md

Run from the repository root (GPU strongly recommended):
    python scripts/experiment_4/04_transformer.py
    python scripts/experiment_4/04_transformer.py --tasks penta --lengths 200 --tokens nt
    # follow-up after step 10 (AI-claim checks): equal-scale embeddings and a convolutional stem
    python scripts/experiment_4/04_transformer.py --tasks tetra penta --tokens nt kmer conv --emb-std 0.02 \
        --out-dir analysis/experiment_4/transformer_fixed
Runtime on an RTX 5050: ~2-4 min per model; 6 models by default.
"""

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lang_common import (ANALYSIS_DIR, AXIS, COLORS, EXP3_CNN_DIR, INK, INK2, LADDER_DIR,  # noqa: E402
                         RANDOM_STATE, SURFACE, bootstrap_auc_ci, encode, get_plt, md_table, style_ax,
                         torch_models)

parser = argparse.ArgumentParser()
parser.add_argument("--lengths", type=int, nargs="+", default=[200])
parser.add_argument("--tasks", nargs="+", default=["tri", "tetra", "penta"])
parser.add_argument("--tokens", nargs="+", default=["nt", "kmer"], choices=["nt", "kmer", "conv"])
parser.add_argument("--emb-std", type=float, default=None,
                    help="Initialise token embeddings with this std (0.02 = same scale as positions). "
                         "Default: PyTorch's std 1, as in the first run.")
parser.add_argument("--epochs", type=int, default=30)
parser.add_argument("--patience", type=int, default=5)
parser.add_argument("--batch", type=int, default=256)
parser.add_argument("--max-train", type=int, default=0, help="Cap on training windows per class (0 = all).")
parser.add_argument("--out-dir", default=os.path.join(ANALYSIS_DIR, "transformer"))
args = parser.parse_args()

torch, nn, one_hot, SeqCNN, SeqTransformer = torch_models()
os.makedirs(os.path.join(args.out_dir, "models"), exist_ok=True)
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"Device: {device}, torch {torch.__version__}", flush=True)
plt = get_plt()


def predict(model, codes, batch=1024):
    model.eval()
    out = []
    with torch.no_grad():
        for s in range(0, len(codes), batch):
            cb = codes[s:s + batch]
            x = one_hot(cb).to(device)
            xr = one_hot(cb, np.ones(len(cb), bool)).to(device)
            out.append(((torch.sigmoid(model(x)) + torch.sigmoid(model(xr))) / 2).cpu().numpy())
    return np.concatenate(out)


results, history = [], []
for L in args.lengths:
    path = os.path.join(LADDER_DIR, f"windows_L{L}.tsv.gz")
    if not os.path.exists(path):
        print(f"Skipping L={L}: {path} not found.")
        continue
    df = pd.read_csv(path, sep="\t", usecols=["sample_id", "split", "kind", "seq"])
    codes_all = encode(df["seq"].tolist())
    df = df.drop(columns="seq")

    # same validation genomes as Experiment 3 step 03 (rng seeded identically, first draw)
    rng = np.random.default_rng(RANDOM_STATE)
    train_genomes = np.array(sorted(df.loc[df.split == "train", "sample_id"].unique()))
    n_val = min(10, max(1, len(train_genomes) // 5))
    val_genomes = set(rng.choice(train_genomes, size=n_val, replace=False))
    role = np.where(df["split"] == "test", "test", np.where(df["sample_id"].isin(val_genomes), "val", "fit"))

    for task in args.tasks:
        sel = df["kind"].isin(["real", task]).to_numpy()
        if not (df.loc[sel, "kind"] == task).any():
            print(f"  L={L} {task}: not in data, skipped")
            continue
        codes = codes_all[sel]
        y = (df.loc[sel, "kind"] == "real").to_numpy().astype(np.float32)
        r = role[sel]
        g = df.loc[sel, "sample_id"].to_numpy()
        fit_idx = np.where(r == "fit")[0]
        if args.max_train:
            fit_idx = np.concatenate([rng.choice(fit_idx[y[fit_idx] == c], size=min(args.max_train, (y[fit_idx] == c).sum()),
                                                 replace=False) for c in (0, 1)])
        val_idx, test_idx = np.where(r == "val")[0], np.where(r == "test")[0]

        for token in args.tokens:
            torch.manual_seed(RANDOM_STATE)
            trng = np.random.default_rng(RANDOM_STATE)
            model = SeqTransformer(L, token=token, k=6, emb_std=args.emb_std).to(device)
            n_par = sum(p.numel() for p in model.parameters())
            opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=0.01)
            warm_steps, step = max(1, int(np.ceil(len(fit_idx) / args.batch))), 0
            lossf = nn.BCEWithLogitsLoss()
            best_auc, best_state, bad, t_task = -1.0, None, 0, time.time()
            print(f"\n=== {token} transformer ({n_par / 1e6:.2f} M params) L={L} real vs {task}: "
                  f"fit {len(fit_idx)}, val {len(val_idx)}, test {len(test_idx)}", flush=True)
            for epoch in range(1, args.epochs + 1):
                t0 = time.time()
                model.train()
                perm = trng.permutation(fit_idx)
                losses = []
                for s in range(0, len(perm), args.batch):
                    b = perm[s:s + args.batch]
                    x = one_hot(codes[b], trng.random(len(b)) < 0.5).to(device)
                    t = torch.as_tensor(y[b]).to(device)
                    for pg in opt.param_groups:
                        pg["lr"] = 1e-3 * min(1.0, (step + 1) / warm_steps)
                    step += 1
                    opt.zero_grad()
                    loss = lossf(model(x), t)
                    loss.backward()
                    nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                    opt.step()
                    losses.append(loss.item())
                val_auc = roc_auc_score(y[val_idx], predict(model, codes[val_idx]))
                history.append({"token": token, "length": L, "task": task, "epoch": epoch,
                                "train_loss": float(np.mean(losses)), "val_auc": val_auc})
                print(f"  epoch {epoch:2d}: loss {np.mean(losses):.4f} | val AUC {val_auc:.4f} ({time.time() - t0:.0f}s)",
                      flush=True)
                if val_auc > best_auc + 1e-4:
                    best_auc, bad = val_auc, 0
                    best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
                else:
                    bad += 1
                    if bad >= args.patience:
                        break
            model.load_state_dict(best_state)
            torch.save(best_state, os.path.join(args.out_dir, "models", f"transformer_{token}_L{L}_{task}.pt"))
            s_test = predict(model, codes[test_idx])
            auc = roc_auc_score(y[test_idx], s_test)
            lo, hi = bootstrap_auc_ci(y[test_idx], s_test, g[test_idx], np.random.default_rng(RANDOM_STATE))
            pd.DataFrame({"sample_id": g[test_idx], "y": y[test_idx], "score": s_test}).to_csv(
                os.path.join(args.out_dir, f"predictions_{token}_L{L}_{task}.csv"), index=False)
            results.append({"model": f"transformer_{token}", "length": L, "task": f"real_vs_{task}",
                            "test_auc": auc, "ci_low": lo, "ci_high": hi, "best_val_auc": best_auc,
                            "epochs_run": epoch, "params": n_par, "minutes": (time.time() - t_task) / 60})
            print(f"  TEST AUC {auc:.3f} [{lo:.3f}, {hi:.3f}]", flush=True)

res = pd.DataFrame(results)
res.to_csv(os.path.join(args.out_dir, "results.csv"), index=False)
pd.DataFrame(history).to_csv(os.path.join(args.out_dir, "history.csv"), index=False)

# references
ref = []
cnn_p = os.path.join(EXP3_CNN_DIR, "results.csv")
if os.path.exists(cnn_p):
    c = pd.read_csv(cnn_p)
    for _, r in c.iterrows():
        ref.append({"model": "CNN (Exp 3)", "length": r["length"], "task": r["task"], "test_auc": r["cnn_test_auc"],
                    "ci_low": r["cnn_ci_low"], "ci_high": r["cnn_ci_high"]})
        if "kmer_lr_k6_test_auc" in r and not pd.isna(r["kmer_lr_k6_test_auc"]):
            ref.append({"model": "6-mer LR (Exp 3)", "length": r["length"], "task": r["task"],
                        "test_auc": r["kmer_lr_k6_test_auc"], "ci_low": np.nan, "ci_high": np.nan})
comb = pd.concat([res, pd.DataFrame(ref)], ignore_index=True) if len(res) else pd.DataFrame(ref)
if len(comb):
    comb = comb[comb["length"].isin(args.lengths) & comb["task"].isin([f"real_vs_{t}" for t in args.tasks])]
    comb.to_csv(os.path.join(args.out_dir, "comparison.csv"), index=False)

    order = {"real_vs_tri": 3, "real_vs_tetra": 4, "real_vs_penta": 5}
    models = [m for m in ["6-mer LR (Exp 3)", "CNN (Exp 3)", "transformer_nt", "transformer_kmer", "transformer_conv"]
              if m in set(comb["model"])]
    lengths = sorted(comb["length"].unique())
    fig, axes = plt.subplots(1, len(lengths), figsize=(5.5 * len(lengths), 4), facecolor=SURFACE, squeeze=False, sharey=True)
    for ax, L in zip(axes[0], lengths):
        style_ax(ax)
        ax.axhline(0.5, color=AXIS, linestyle="--", linewidth=1)
        tasks = sorted(comb.loc[comb.length == L, "task"].unique(), key=lambda t: order.get(t, 9))
        x = np.arange(len(tasks))
        for i, m in enumerate(models):
            d = comb[(comb.length == L) & (comb.model == m)].set_index("task").reindex(tasks)
            off = (i - (len(models) - 1) / 2) * 0.18
            yerr = None
            if d["ci_low"].notna().any():
                yerr = [(d["test_auc"] - d["ci_low"]).fillna(0), (d["ci_high"] - d["test_auc"]).fillna(0)]
            ax.errorbar(x + off, d["test_auc"], yerr=yerr, marker="os^D"[i % 4], linestyle="none", color=COLORS[i],
                        markersize=8, capsize=3, markeredgecolor=SURFACE, label=m.replace("_", " "))
        ax.set_xticks(x)
        ax.set_xticklabels([t.replace("real_vs_", "real vs ") for t in tasks])
        ax.set_title(f"{L} bp windows", color=INK, fontsize=10, loc="left")
    axes[0][0].set_ylabel("Test ROC-AUC (20 held-out genomes)", color=INK2)
    h, lab = axes[0][0].get_legend_handles_labels()
    fig.legend(h, lab, frameon=False, fontsize=8, labelcolor=INK2, loc="lower center", ncol=len(models))
    fig.suptitle("Transformer vs CNN vs k-mer counts", color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.08, 1, 0.93))
    fig.savefig(os.path.join(args.out_dir, "transformer_vs_cnn.png"), dpi=150, facecolor=SURFACE)
    plt.close(fig)

with open(os.path.join(args.out_dir, "report.md"), "w") as fh:
    fh.write("\n".join(["# Experiment 4 - Step 04: transformer vs CNN", "",
                        "Same splits, augmentation and early-stopping protocol as the Experiment 3 CNN.", "",
                        md_table(comb if len(comb) else res), "", "Figure: `transformer_vs_cnn.png`.", ""]))
if len(res):
    print("\n" + res.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print(f"\nOutputs written to {args.out_dir}/")
