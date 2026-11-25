"""
Experiment 4 - Step 07: what did the models learn? (brief Task 5)
================================================================

A. Disease model: which 6-mers push a genome toward HP or NHP?
   Logistic regression on genome-level canonical 6-mer frequencies (80 training genomes).
   For each top word:
     - within-class project R2: do projects of the SAME class disagree on this word?
       (near 1 = the word behaves like a lab marker, not a disease marker)
     - known E. coli element, if any
   Stability: the top-50 words are refitted in every fold of
     S1 random genome folds and S3 lab + lineage held out (Experiment 2 G4);
     Jaccard overlap between folds. Words that reflect biology should be stable.

B. CNN filters (Experiment 3 models): what does each first-layer filter detect?
   For every filter of every CNN found (default analysis/experiment_3/cnn*/models/*.pt):
     - importance: drop in test AUC when the filter is switched off (ablation)
     - motif: position weight matrix of the 9-mers that activate it most on real
       test windows, its information content, consensus, and the best match to
       known elements (REP, tRNA arms, Chi, GATC, promoter boxes, RBS)
     - rhythm: period-3 score = autocorrelation of the filter's activation along a
       window at lag 3 minus the mean at lags 2 and 4; real windows vs the same
       windows mono-shuffled. Codon-phase filters score high on real DNA only.

Inputs
    data/processed/experiment_4/genome_kmer_counts.npz                (step 01)
    data/processed/experiment_3/ladder/windows_L200.tsv.gz             (Experiment 3)
    analysis/experiment_3/cnn*/models/cnn_L*_*.pt                      (Experiment 3 CNNs)
    data/metadata/ecoli/experiment_1/cv_folds.csv, analysis/experiment_2/lineage/lineage_table.csv

Outputs (analysis/experiment_4/interpret/)
    disease_top_words.csv, disease_stability.csv
    cnn_filters_{model}.csv, cnn_logos_{model}.png
    report.md

Run from the repository root:
    python scripts/experiment_4/07_interpret.py
    python scripts/experiment_4/07_interpret.py --models analysis/experiment_3/cnn/models/cnn_L200_penta.pt
Runtime: ~5 min (GPU) / ~15 min (CPU).
"""

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lang_common import (ANALYSIS_DIR, CORPUS_DIR, INK, INK2, LADDER_DIR, RANDOM_STATE, SURFACE,  # noqa: E402
                         canonical_map, decode_kmer, encode, get_plt, klet_shuffle, load_genome_table, md_table,
                         revcomp, style_ax, torch_models)

parser = argparse.ArgumentParser()
parser.add_argument("--models", nargs="*", default=None, help="CNN .pt files (default: every Experiment 3 CNN found).")
parser.add_argument("--windows", type=int, default=3000, help="Real test windows per class used for filters.")
parser.add_argument("--top-activations", type=int, default=500)
parser.add_argument("--out-dir", default=os.path.join(ANALYSIS_DIR, "interpret"))
args = parser.parse_args()
os.makedirs(args.out_dir, exist_ok=True)
plt = get_plt()
rng = np.random.default_rng(RANDOM_STATE)
report = ["# Experiment 4 - Step 07: what did the models learn?", ""]

KNOWN = {
    "REP palindrome": ["GCCGGATGCGGCGTGAACGCCTTATCCGGCCTAC", "GCCTGATGCGACGCTGGCGCGTCTTATCAGGCCTAC"],
    "tRNA D-arm": ["AGCTCAGTTGGTAGAGC"], "tRNA T-arm": ["GGTTCGAATCC"],
    "Chi site": ["GCTGGTGG"], "Dam site": ["GATC"],
    "Promoter -10": ["TATAAT"], "Promoter -35": ["TTGACA"], "Shine-Dalgarno": ["AGGAGG"],
}


def known_word(word):
    hits = [n for n, seqs in KNOWN.items() for s in seqs if len(word) <= len(s) and (word in s or revcomp(word) in s)]
    return "; ".join(sorted(set(hits)))


# --------------------------------------------------
# A. Disease model words
# --------------------------------------------------

npz = os.path.join(CORPUS_DIR, "genome_kmer_counts.npz")
if os.path.exists(npz):
    print("A. Disease model words ...", flush=True)
    Z = np.load(npz, allow_pickle=True)
    ids = list(Z["sample_ids"])
    g = load_genome_table().set_index("sample_id").loc[ids].reset_index()
    canon, cols = canonical_map(6)
    remap = np.full(4096, -1)
    remap[cols] = np.arange(len(cols))
    c6 = Z["counts_k6"].astype(float)
    X = np.zeros((len(ids), len(cols)))
    np.add.at(X.T, remap[canon], c6.T)
    X = X / X.sum(axis=1, keepdims=True)
    words = np.array([decode_kmer(c, 6) for c in cols])
    tr = (g["split"] == "train").to_numpy()
    Xt, gt = X[tr], g[tr].reset_index(drop=True)
    y = (gt["label"] == "HP").to_numpy().astype(int)

    def fit_coef(rows):
        m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=5000)).fit(Xt[rows], y[rows])
        return m[-1].coef_[0]

    coef = fit_coef(np.arange(len(y)))
    proj = gt["project"].to_numpy()

    def within_r2(col):
        tot = res = 0.0
        for cl in (0, 1):
            v, p = col[y == cl], proj[y == cl]
            tot += ((v - v.mean()) ** 2).sum()
            res += sum(((v[p == q] - v[p == q].mean()) ** 2).sum() for q in np.unique(p))
        return 1 - res / tot if tot > 0 else np.nan

    order = np.argsort(coef)
    top = list(order[-15:][::-1]) + list(order[:15])
    all_r2 = np.array([within_r2(Xt[:, j]) for j in range(Xt.shape[1])])
    tw = pd.DataFrame({"word": words[top], "pushes_toward": ["HP"] * 15 + ["NHP"] * 15, "coefficient": coef[top],
                       "freq_HP": Xt[y == 1][:, top].mean(axis=0), "freq_NHP": Xt[y == 0][:, top].mean(axis=0),
                       "within_class_project_R2": all_r2[top],
                       "known_element": [known_word(w) for w in words[top]]})
    tw.to_csv(os.path.join(args.out_dir, "disease_top_words.csv"), index=False)

    # stability across folds
    folds_path = "data/metadata/ecoli/experiment_1/cv_folds.csv"
    f1 = (pd.read_csv(folds_path).set_index("sample_id")["cv_fold"].reindex(gt["sample_id"]).to_numpy()
          if os.path.exists(folds_path) else rng.integers(0, 5, len(gt)))
    stab = []
    for sname, folds in [("S1 random genome folds", f1), ("S3 lab + lineage held out", gt["phylogroup"].to_numpy())]:
        tops, aucs = [], []
        for f in pd.unique(folds):
            test = folds == f
            train = ~test
            if sname.startswith("S3"):
                train &= ~np.isin(proj, np.unique(proj[test]))
            if len(np.unique(y[train])) < 2:
                continue
            c = fit_coef(np.where(train)[0])
            tops.append(set(np.argsort(-np.abs(c))[:50]))
        jac = [len(a & b) / len(a | b) for i, a in enumerate(tops) for b in tops[i + 1:]]
        full = set(np.argsort(-np.abs(coef))[:50])
        stab.append({"scheme": sname, "folds": len(tops), "mean_jaccard_top50_between_folds": float(np.mean(jac)) if jac else np.nan,
                     "mean_overlap_with_full_model_top50": float(np.mean([len(t & full) / 50 for t in tops])) if tops else np.nan})
    stab = pd.DataFrame(stab)
    stab.to_csv(os.path.join(args.out_dir, "disease_stability.csv"), index=False)
    report += ["## A. Words the HP/NHP model relies on", "",
               f"Median within-class project R2 over all 6-mers: {np.nanmedian(all_r2):.2f} "
               "(reference for what an arbitrary word looks like).", "",
               md_table(tw, "{:.3g}"), "", "Stability of the top-50 words across folds:", "", md_table(stab), ""]
    print(tw.head(10).to_string(index=False))
    print(stab.to_string(index=False))
else:
    print(f"A. skipped: {npz} not found (step 01).")


# --------------------------------------------------
# B. CNN filters
# --------------------------------------------------

models = args.models if args.models is not None else sorted(glob.glob("analysis/experiment_3/cnn*/models/cnn_L*_*.pt"))
ladder = os.path.join(LADDER_DIR, "windows_L200.tsv.gz")
if models and os.path.exists(ladder):
    torch, nn, one_hot, SeqCNN, _ = torch_models()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    df = pd.read_csv(ladder, sep="\t", usecols=["split", "window_id", "kind", "seq"])
    df = df[df["split"] == "test"]
    real = df[df["kind"] == "real"].sample(min(args.windows, (df["kind"] == "real").sum()), random_state=RANDOM_STATE)
    real_codes = encode(real["seq"].tolist())
    mono_codes = encode([klet_shuffle(s, 1, rng) for s in real["seq"]])
    L = real_codes.shape[1]
    known_seqs = [(n, s) for n, seqs in KNOWN.items() for s0 in seqs for s in (s0, revcomp(s0)) if len(s0) >= 6]

    def activations(m, codes, batch=512):
        out = []
        with torch.no_grad():
            for s in range(0, len(codes), batch):
                out.append(torch.relu(m.convs[0](one_hot(codes[s:s + batch]).to(device))).cpu().numpy())
        return np.concatenate(out)          # (N, C, L)

    def predict(m, codes, batch=1024):
        out = []
        with torch.no_grad():
            for s in range(0, len(codes), batch):
                x = one_hot(codes[s:s + batch]).to(device)
                xr = one_hot(codes[s:s + batch], np.ones(len(codes[s:s + batch]), bool)).to(device)
                out.append(((torch.sigmoid(m(x)) + torch.sigmoid(m(xr))) / 2).cpu().numpy())
        return np.concatenate(out)

    def period3(A):
        """A: (N, L) activation profiles -> mean over windows of ac(3) - (ac(2) + ac(4)) / 2."""
        A = A - A.mean(axis=1, keepdims=True)
        den = (A * A).sum(axis=1) + 1e-9

        def ac(l):
            return (A[:, :-l] * A[:, l:]).sum(axis=1) / den
        return float(np.mean(ac(3) - (ac(2) + ac(4)) / 2))

    null_sets = [[(n, klet_shuffle(s, 1, rng)) for n, s in known_seqs] for _ in range(20)]

    def match_known(pwm, seqs=None):
        best = (0.0, "")
        w = pwm.shape[0]
        for name, s in (seqs or known_seqs):
            for off in range(-(w - 6), len(s) - 5):
                pos = [(i, off + i) for i in range(w) if 0 <= off + i < len(s)]
                if len(pos) < 6:
                    continue
                score = np.mean([pwm[i, "ACGT".index(s[j])] for i, j in pos])
                if score > best[0]:
                    best = (score, name)
        return best

    report += ["## B. CNN filters", "",
               "Importance = drop in test AUC when the filter is switched off. Period-3 score: real windows vs "
               "the same windows mono-shuffled. Known-element match = mean probability the filter's PWM gives "
               "to the element's letters over >= 6 aligned positions (0.25 = random); an element is named only "
               "if the match beats the best match to 20 letter-shuffled copies of all known elements.", ""]
    for mp in models:
        mname = os.path.basename(mp).replace(".pt", "")
        task = mname.split("_")[-1]
        tag = os.path.basename(os.path.dirname(os.path.dirname(mp))) + "_" + mname.replace("cnn_", "", 1)
        print(f"\nB. {mp}", flush=True)
        m = SeqCNN().to(device)
        try:
            m.load_state_dict(torch.load(mp, map_location=device))
        except Exception as e:  # noqa: BLE001
            print(f"  could not load ({e}); skipped")
            continue
        m.eval()
        shuf = df[df["kind"] == task]
        if len(shuf) == 0:
            print(f"  no '{task}' windows in the ladder file; skipped")
            continue
        shuf = shuf.sample(min(len(real), len(shuf)), random_state=RANDOM_STATE)
        X_eval = np.concatenate([real_codes, encode(shuf["seq"].tolist())])
        y_eval = np.r_[np.ones(len(real)), np.zeros(len(shuf))]
        base_auc = roc_auc_score(y_eval, predict(m, X_eval))
        Ar = activations(m, real_codes)
        Am = activations(m, mono_codes)
        W = m.convs[0].weight.shape[2]
        half = W // 2
        padded = np.pad(real_codes, ((0, 0), (half, half)), constant_values=4)
        rows = []
        pwms = {}
        for f in range(Ar.shape[1]):
            # ablation
            with torch.no_grad():
                w0, b0 = m.convs[0].weight[f].clone(), m.convs[0].bias[f].clone()
                m.convs[0].weight[f] = 0
                m.convs[0].bias[f] = 0
                auc_off = roc_auc_score(y_eval, predict(m, X_eval))
                m.convs[0].weight[f] = w0
                m.convs[0].bias[f] = b0
            # PWM from top activations
            flat = Ar[:, f, :].ravel()
            top = np.argpartition(-flat, args.top_activations)[:args.top_activations]
            wi, pi = np.unravel_index(top, Ar[:, f, :].shape)
            seg = np.stack([padded[a, p:p + W] for a, p in zip(wi, pi)])
            cnt = np.stack([(seg == b).sum(axis=0) for b in range(4)], axis=1).astype(float) + 0.25
            pwm = cnt / cnt.sum(axis=1, keepdims=True)
            ic = (2 + (pwm * np.log2(pwm)).sum(axis=1))
            cons = "".join("ACGT"[j] if ic[i] > 0.5 else "acgt"[j] if ic[i] > 0.2 else "n"
                           for i, j in enumerate(pwm.argmax(axis=1)))
            score, elem = match_known(pwm)
            # null: the same PWM against letter-shuffled copies of the known elements
            null_best = max(match_known(pwm, ns)[0] for ns in null_sets)
            pwms[f] = (pwm, ic)
            rows.append({"filter": f, "auc_drop_when_off": base_auc - auc_off, "information_bits": float(ic.sum()),
                         "consensus": cons, "best_known_element": elem if score > null_best else "",
                         "match_score": score, "match_null_max": null_best, "period3_real": period3(Ar[:, f, :]),
                         "period3_mono_shuffled": period3(Am[:, f, :]),
                         "mean_activation_real": float(Ar[:, f, :].mean()),
                         "mean_activation_mono": float(Am[:, f, :].mean())})
        fd = pd.DataFrame(rows).sort_values("auc_drop_when_off", ascending=False)
        fd["period3_excess"] = fd["period3_real"] - fd["period3_mono_shuffled"]
        fd.to_csv(os.path.join(args.out_dir, f"cnn_filters_{tag}.csv"), index=False)

        # logos of the 12 most important filters
        topf = fd.head(12)
        fig, axes = plt.subplots(3, 4, figsize=(13, 6.5), facecolor=SURFACE)
        base_col = {"A": "#1baf7a", "C": "#2a78d6", "G": "#d6a32a", "T": "#eb6834"}
        for ax, (_, r) in zip(axes.ravel(), topf.iterrows()):
            style_ax(ax, grid_axis=None)
            pwm, ic = pwms[int(r["filter"])]
            for i in range(W):
                bottom = 0.0
                for j in np.argsort(pwm[i]):
                    h = pwm[i, j] * ic[i]
                    ax.bar(i, h, bottom=bottom, width=0.9, color=base_col["ACGT"[j]], linewidth=0)
                    if h > 0.25:
                        ax.text(i, bottom + h / 2, "ACGT"[j], ha="center", va="center", color="white", fontsize=9,
                                fontweight="bold")
                    bottom += h
            ax.set_ylim(0, 2)
            ax.set_xticks([])
            lab = f"f{int(r['filter'])}  dAUC {r['auc_drop_when_off']:.3f}"
            if r["best_known_element"]:
                lab += f"\n{r['best_known_element']}"
            if r["period3_excess"] > 0.05:
                lab += "  period-3"
            ax.set_title(lab, color=INK, fontsize=8, loc="left")
        for ax in axes.ravel()[len(topf):]:
            ax.axis("off")
        fig.suptitle(f"{tag}: the 12 most important first-layer filters (letter height = information, bits)",
                     color=INK, fontsize=10, x=0.01, ha="left")
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        fig.savefig(os.path.join(args.out_dir, f"cnn_logos_{tag}.png"), dpi=140, facecolor=SURFACE)
        plt.close(fig)

        n_p3 = int((fd["period3_excess"] > 0.05).sum())
        n_known = int((fd["best_known_element"] != "").sum())
        summary = (f"{tag}: test AUC {base_auc:.3f} on these windows; {n_p3}/{len(fd)} filters with period-3 excess > 0.05; "
                   f"{n_known} filters match a known element. Top filter importance {fd['auc_drop_when_off'].max():.3f}.")
        print("  " + summary)
        show = fd.head(12)[["filter", "auc_drop_when_off", "information_bits", "consensus", "best_known_element",
                            "match_score", "match_null_max", "period3_real", "period3_mono_shuffled"]]
        report += [f"### {tag}", "", summary, "", md_table(show), "", f"Logos: `cnn_logos_{tag}.png`.", ""]
else:
    print("B. skipped: no Experiment 3 CNN models or ladder windows found.")
    report += ["## B. CNN filters", "", "Skipped: no CNN models found.", ""]

with open(os.path.join(args.out_dir, "report.md"), "w") as fh:
    fh.write("\n".join(report))
print(f"\nOutputs written to {args.out_dir}/")
