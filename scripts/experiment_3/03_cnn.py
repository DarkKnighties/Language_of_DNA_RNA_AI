"""
Experiment 3 - Step 03: 1D CNN on raw sequence, compared with k-mer models
==========================================================================

Question
    Step 02 showed real DNA is still distinguishable from 4-let and 5-let
    shuffles using 6-mer frequencies, but not perfectly (e.g. real vs penta at
    200 bp: AUC 0.61). A k-mer bag throws away WHERE each k-mer sits. Does a
    model that reads the sequence directly find more order than k-mer counts?

Model (small, CPU-friendly; fixed hyper-parameters, no tuning on test genomes)
    one-hot (4 x L)
    -> Conv1d 64, width 9          -> ReLU
    -> Conv1d 64, width 9, dil 2   -> ReLU
    -> Conv1d 64, width 9, dil 4   -> ReLU     (receptive field ~ 57 bp)
    -> global max-pool + mean-pool -> dropout 0.2 -> Linear(128 -> 1)
    Training: Adam 1e-3, weight decay 1e-4, batch 256, up to 15 epochs,
    early stopping (patience 3) on validation AUC. Random reverse-complement
    augmentation, so the CNN sees both strands like the canonical k-mer models.

Splits
    Experiment 1's 80 training genomes -> 70 fit + 10 validation (by genome)
    Experiment 1's 20 test genomes     -> test only, scored once at the end
    95% CI by bootstrapping test genomes (same as step 02).

Inputs
    data/processed/experiment_3/ladder/windows_L{L}.tsv.gz      (step 01 ladder)
    analysis/experiment_3/kmer_ladder/results.csv               (step 02, for comparison)

Outputs (analysis/experiment_3/cnn/)
    results.csv                 task x length: CNN test AUC + CI, epochs, k-mer LR (k=6) AUC
    history.csv                 per-epoch train loss / validation AUC
    predictions_L{L}_{task}.csv test-window scores
    models/cnn_L{L}_{task}.pt
    cnn_vs_kmer.png
    report.md

Run from the repository root:
    python scripts/experiment_3/03_cnn.py                         # tri, tetra, penta at 200 and 500 bp
    python scripts/experiment_3/03_cnn.py --tasks penta --lengths 200   # one quick model
    python scripts/experiment_3/03_cnn.py --max-train 20000       # cap training windows for speed
"""

import argparse
import os
import time

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from sklearn.metrics import roc_auc_score

# --------------------------------------------------
# Configuration
# --------------------------------------------------

DATA_DIR = "data/processed/experiment_3/ladder"
KMER_RESULTS = "analysis/experiment_3/kmer_ladder/results.csv"
OUTPUT_DIR = "analysis/experiment_3/cnn"
RANDOM_STATE = 42
N_VAL_GENOMES = 10
N_BOOT = 200

parser = argparse.ArgumentParser()
parser.add_argument("--lengths", type=int, nargs="+", default=[200, 500])
parser.add_argument("--tasks", nargs="+", default=["tri", "tetra", "penta"],
                    help="Shuffle types to contrast with real (mono di tri tetra penta).")
parser.add_argument("--epochs", type=int, default=15)
parser.add_argument("--patience", type=int, default=3)
parser.add_argument("--batch", type=int, default=256)
parser.add_argument("--max-train", type=int, default=0,
                    help="Cap on training windows per class (0 = use all).")
parser.add_argument("--threads", type=int, default=0, help="Torch CPU threads (0 = all).")
parser.add_argument("--data-dir", default=None, help="Default data/processed/experiment_3/ladder")
parser.add_argument("--kmer-results", default=None, help="Default analysis/experiment_3/kmer_ladder/results.csv")
parser.add_argument("--out-dir", default=None, help="Default analysis/experiment_3/cnn")
args = parser.parse_args()

DATA_DIR = args.data_dir or DATA_DIR
KMER_RESULTS = args.kmer_results or KMER_RESULTS
OUTPUT_DIR = args.out_dir or OUTPUT_DIR
os.makedirs(os.path.join(OUTPUT_DIR, "models"), exist_ok=True)
torch.manual_seed(RANDOM_STATE)
rng = np.random.default_rng(RANDOM_STATE)
if args.threads:
    torch.set_num_threads(args.threads)
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"Device: {device}, torch {torch.__version__}, threads {torch.get_num_threads()}", flush=True)

COLORS = {"c1": "#2a78d6", "c2": "#eb6834"}
INK, INK2, MUTED, GRID, AXIS, SURFACE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"


# --------------------------------------------------
# Data
# --------------------------------------------------

LUT = np.full(256, 255, dtype=np.uint8)
for i, ch in enumerate(b"ACGT"):
    LUT[ch] = i


def encode(seqs):
    arr = np.frombuffer("".join(seqs).encode(), dtype=np.uint8)
    codes = LUT[arr].reshape(len(seqs), -1)
    if (codes == 255).any():
        raise ValueError("Non-ACGT symbol in input.")
    return codes


def one_hot(codes_batch, rc_mask=None):
    """codes (B, L) uint8 -> float tensor (B, 4, L); optionally reverse-complement some rows."""
    c = torch.as_tensor(codes_batch, dtype=torch.long)
    if rc_mask is not None and rc_mask.any():
        m = torch.as_tensor(rc_mask)
        c[m] = 3 - c[m].flip(dims=[1])          # A<->T, C<->G, reversed
    return nn.functional.one_hot(c, 4).permute(0, 2, 1).float()


# --------------------------------------------------
# Model
# --------------------------------------------------

class SeqCNN(nn.Module):
    def __init__(self, channels=64, width=9):
        super().__init__()
        self.convs = nn.Sequential(
            nn.Conv1d(4, channels, width, padding="same"), nn.ReLU(),
            nn.Conv1d(channels, channels, width, padding="same", dilation=2), nn.ReLU(),
            nn.Conv1d(channels, channels, width, padding="same", dilation=4), nn.ReLU(),
        )
        self.drop = nn.Dropout(0.2)
        self.head = nn.Linear(2 * channels, 1)

    def forward(self, x):
        h = self.convs(x)
        h = torch.cat([h.amax(dim=2), h.mean(dim=2)], dim=1)
        return self.head(self.drop(h)).squeeze(1)


def predict(model, codes, batch=1024):
    model.eval()
    out = []
    with torch.no_grad():
        for s in range(0, len(codes), batch):
            x = one_hot(codes[s:s + batch]).to(device)
            # average both strands at prediction time
            xr = one_hot(codes[s:s + batch], np.ones(len(codes[s:s + batch]), bool)).to(device)
            out.append(((torch.sigmoid(model(x)) + torch.sigmoid(model(xr))) / 2).cpu().numpy())
    return np.concatenate(out)


def genome_bootstrap_auc(y, s, genomes):
    uniq = np.unique(genomes)
    pos = {g: np.where(genomes == g)[0] for g in uniq}
    vals = []
    for _ in range(N_BOOT):
        ix = np.concatenate([pos[g] for g in rng.choice(uniq, size=len(uniq), replace=True)])
        if len(np.unique(y[ix])) == 2:
            vals.append(roc_auc_score(y[ix], s[ix]))
    return np.percentile(vals, [2.5, 97.5])


# --------------------------------------------------
# Run
# --------------------------------------------------

kmer = pd.read_csv(KMER_RESULTS) if os.path.exists(KMER_RESULTS) else None
results, history = [], []

for L in args.lengths:
    path = os.path.join(DATA_DIR, f"windows_L{L}.tsv.gz")
    if not os.path.exists(path):
        print(f"Skipping L={L}: {path} not found.")
        continue
    df = pd.read_csv(path, sep="\t", usecols=["sample_id", "split", "kind", "seq"])
    codes_all = encode(df["seq"].tolist())
    df = df.drop(columns="seq")

    train_genomes = np.array(sorted(df.loc[df.split == "train", "sample_id"].unique()))
    n_val = min(N_VAL_GENOMES, max(1, len(train_genomes) // 5))
    val_genomes = set(rng.choice(train_genomes, size=n_val, replace=False))
    role = np.where(df["split"] == "test", "test",
                    np.where(df["sample_id"].isin(val_genomes), "val", "fit"))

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
            keep = []
            for cls in (0, 1):
                ci = fit_idx[y[fit_idx] == cls]
                keep.append(rng.choice(ci, size=min(args.max_train, len(ci)), replace=False))
            fit_idx = np.concatenate(keep)
        val_idx, test_idx = np.where(r == "val")[0], np.where(r == "test")[0]

        torch.manual_seed(RANDOM_STATE)
        model = SeqCNN().to(device)
        opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
        lossf = nn.BCEWithLogitsLoss()
        best_auc, best_state, bad, t_task = -1.0, None, 0, time.time()
        print(f"\n=== L={L} real vs {task}: fit {len(fit_idx)}, val {len(val_idx)}, "
              f"test {len(test_idx)} windows", flush=True)

        for epoch in range(1, args.epochs + 1):
            t0 = time.time()
            model.train()
            perm = rng.permutation(fit_idx)
            losses = []
            for s in range(0, len(perm), args.batch):
                b = perm[s:s + args.batch]
                x = one_hot(codes[b], rng.random(len(b)) < 0.5).to(device)
                t = torch.as_tensor(y[b]).to(device)
                opt.zero_grad()
                loss = lossf(model(x), t)
                loss.backward()
                opt.step()
                losses.append(loss.item())
            val_auc = roc_auc_score(y[val_idx], predict(model, codes[val_idx]))
            history.append({"length": L, "task": task, "epoch": epoch,
                            "train_loss": float(np.mean(losses)), "val_auc": val_auc})
            print(f"  epoch {epoch:2d}: loss {np.mean(losses):.4f} | val AUC {val_auc:.4f} "
                  f"({time.time() - t0:.0f}s)", flush=True)
            if val_auc > best_auc + 1e-4:
                best_auc, bad = val_auc, 0
                best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
            else:
                bad += 1
                if bad >= args.patience:
                    break

        model.load_state_dict(best_state)
        torch.save(best_state, os.path.join(OUTPUT_DIR, "models", f"cnn_L{L}_{task}.pt"))
        s_test = predict(model, codes[test_idx])
        auc = roc_auc_score(y[test_idx], s_test)
        lo, hi = genome_bootstrap_auc(y[test_idx], s_test, g[test_idx])
        pd.DataFrame({"sample_id": g[test_idx], "y": y[test_idx], "score": s_test}).to_csv(
            os.path.join(OUTPUT_DIR, f"predictions_L{L}_{task}.csv"), index=False)

        lr6 = np.nan
        if kmer is not None:
            m = kmer[(kmer.length == L) & (kmer.task == f"real_vs_{task}") &
                     (kmer.model == "LR") & (kmer.k == 6)]
            lr6 = float(m["test_auc"].iloc[0]) if len(m) else np.nan
        results.append({"length": L, "task": f"real_vs_{task}", "cnn_test_auc": auc,
                        "cnn_ci_low": lo, "cnn_ci_high": hi, "best_val_auc": best_auc,
                        "epochs_run": epoch, "kmer_lr_k6_test_auc": lr6,
                        "minutes": (time.time() - t_task) / 60})
        print(f"  TEST AUC {auc:.3f} [{lo:.3f}, {hi:.3f}]   (6-mer LR: {lr6:.3f})", flush=True)

res = pd.DataFrame(results)
res.to_csv(os.path.join(OUTPUT_DIR, "results.csv"), index=False)
pd.DataFrame(history).to_csv(os.path.join(OUTPUT_DIR, "history.csv"), index=False)


# --------------------------------------------------
# Figure: CNN vs 6-mer LR per task, one panel per length
# --------------------------------------------------

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    order = {"real_vs_mono": 1, "real_vs_di": 2, "real_vs_tri": 3, "real_vs_tetra": 4, "real_vs_penta": 5}
    lengths = sorted(res["length"].unique())
    fig, axes = plt.subplots(1, len(lengths), figsize=(5 * len(lengths), 4), sharey=True,
                             facecolor=SURFACE, squeeze=False)
    for ax, L in zip(axes[0], lengths):
        d = res[res.length == L].sort_values("task", key=lambda t: t.map(order))
        x = np.arange(len(d))
        ax.set_facecolor(SURFACE)
        for side in ["top", "right"]:
            ax.spines[side].set_visible(False)
        for side in ["left", "bottom"]:
            ax.spines[side].set_color(AXIS)
        ax.tick_params(colors=MUTED, labelcolor=INK2, labelsize=9)
        ax.grid(True, axis="y", color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.axhline(0.5, color=AXIS, linewidth=1, linestyle="--")
        ax.plot(x - 0.12, d["kmer_lr_k6_test_auc"], color=COLORS["c1"], marker="o", markersize=9,
                linestyle="none", markeredgecolor=SURFACE, markeredgewidth=2,
                label="6-mer frequencies + LR")
        ax.errorbar(x + 0.12, d["cnn_test_auc"],
                    yerr=[d["cnn_test_auc"] - d["cnn_ci_low"], d["cnn_ci_high"] - d["cnn_test_auc"]],
                    color=COLORS["c2"], marker="s", markersize=9, linestyle="none",
                    elinewidth=2, capsize=3,
                    markeredgecolor=SURFACE, markeredgewidth=2, label="1D CNN on sequence")
        ax.set_xticks(x)
        ax.set_xlim(-0.5, len(d) - 0.5)
        ax.set_xticklabels([t.replace("real_vs_", "real vs ") for t in d["task"]])
        ax.set_title(f"{L} bp windows", color=INK, fontsize=11, loc="left")
        ax.set_ylim(0.4, 1.02)
    axes[0][0].set_ylabel("Test ROC-AUC (20 held-out genomes)", color=INK2)
    handles, labels = axes[0][0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=9, labelcolor=INK2, loc="lower center", ncol=2)
    fig.suptitle("Does reading the sequence beat counting k-mers?", color=INK, fontsize=12,
                 x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.07, 1, 0.93))
    fig.savefig(os.path.join(OUTPUT_DIR, "cnn_vs_kmer.png"), dpi=150, facecolor=SURFACE)
    plt.close(fig)
except ImportError:
    print("matplotlib not available; skipping figure.")


# --------------------------------------------------
# Report
# --------------------------------------------------

def md(frame):
    cols = [str(c) for c in frame.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in frame.iterrows():
        out.append("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r) + " |")
    return "\n".join(out)


with open(os.path.join(OUTPUT_DIR, "report.md"), "w") as fh:
    fh.write("\n".join([
        "# Experiment 3 — Step 03: 1D CNN vs k-mer LR", "",
        "Fit: 70 training genomes; early stopping on 10 validation genomes; "
        "test: Experiment 1's 20 held-out genomes. CI: bootstrap over test genomes.", "",
        md(res), "", "Figure: `cnn_vs_kmer.png`.", "",
    ]))

pd.set_option("display.width", 160)
print("\n=== CNN vs 6-mer LR (test ROC-AUC) ===")
print(res[["length", "task", "cnn_test_auc", "cnn_ci_low", "cnn_ci_high", "kmer_lr_k6_test_auc",
           "epochs_run", "minutes"]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print(f"\nOutputs written to {OUTPUT_DIR}/")
