"""
Experiment 4 - Step 10: test the AI-generated explanations (brief Task 6)
========================================================================

Four AI tools (ChatGPT, Gemini, Claude, DeepSeek) explained the 11 observations in
docs/ai_explanations/prompt.md. Several of their explanations make predictions that
our data can check directly. This script runs those checks; the verdict per claim
goes into docs/ai_explanations/claims_log.csv.

V1  Do the transformers use word ORDER at all?
    Claim (Claude, Obs 9): the transformers are effectively permutation-invariant, so the
    nucleotide model sees only base composition (which every shuffle keeps -> AUC 0.5)
    and the 6-mer model sees a bag of 6-mers (-> same AUC as 6-mer counts).
    Test: score test windows with the trained models twice - normally, and with the
    positional embeddings set to zero. Identical predictions = position is not used.
    Also: training-set AUC of the nucleotide model (collapsed model -> ~0.5 even there).
    Also (Gemini's alternative, "no learning-rate warm-up"): the models had warm-up.

V2  Are some "shuffles" identical to the original window?
    Claim (Claude, Obs 2): short windows have few Eulerian paths, so some k-let
    shuffles reproduce the original and cap the achievable AUC.
    Test: share of shuffled windows identical to their source, per shuffle order.

V3  Is the "position modulo 3" gain specific to period 3?
    Claim (Claude, DeepSeek, Obs 3): only period 3 (codons) should help; periods 2, 4,
    5 should not (6 includes 3).
    Test: the Experiment 3 frame features (words of length 1-4 counted by position mod p,
    sorted across phases) for p = 2..6, logistic regression, real vs 5-let shuffle, 200 bp.

V4  Why is CTAG avoided?
    Competing claims (Obs 8):
      - stop-codon / codon-usage effect (Gemini's and Claude's alternative; ChatGPT, DeepSeek)
      - frame-independent selection, e.g. restriction / repair (Gemini's and Claude's main)
    Test: observed / expected inside genes with a PHASE-AWARE Markov model (it already knows
    codon usage at each codon position, so codon effects cancel), separately for each codon
    register, and in intergenic DNA (no reading frame). Frame-independent avoidance ->
    still depleted in intergenic DNA and in registers that create neither TAG nor CTA.

V5  Does the CNN transfer to other species because of codon periodicity?
    Claim (Claude, Gemini, Obs 10): CNN AUC per species tracks the strength of the
    codon-position signal (GC3 vs GC1/GC2), not GC content as such.
    Test: per species, GC3 - (GC1 + GC2) / 2 and a phase-contrast score from predicted genes;
    Spearman correlation with the CNN AUC from step 08.

V6  Codon embeddings: synonymy or spelling? (Claude, Gemini, DeepSeek, ChatGPT, Obs 6)
    From step 03's codon_similarity.csv: mean cosine for pairs grouped by
    (synonymous?) x (share first two letters?). If synonymous codons from DIFFERENT codon
    boxes (e.g. Leu TTA vs CTG) are no closer than random pairs, the embedding recognises
    codon boxes, not synonymy as such.

Inputs
    analysis/experiment_4/transformer/models/*.pt, data/processed/experiment_3/ladder/windows_L200.tsv.gz,
    analysis/experiment_4/unseen_genomes/results.csv, analysis/experiment_4/embeddings/codon_similarity.csv,
    E. coli FASTAs (Experiment 1 inventory), data/genomes/other/*.fna

Outputs (analysis/experiment_4/ai_claims/)
    v1_transformer_position.csv, v2_identical_shuffles.csv, v3_period_control.csv,
    v4_word_oe_by_region.csv, v5_periodicity_vs_transfer.csv, v6_codon_boxes.csv, report.md

Run from the repository root:
    python scripts/experiment_4/10_verify_ai_claims.py --fasta data/genomes/other/*.fna \\
        --names Pseudomonas Salmonella Bacillus Staphylococcus Mycobacterium Klebsiella
Runtime: ~10-15 min (gene prediction on 26 genomes dominates).
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lang_common import (ANALYSIS_DIR, LADDER_DIR, RANDOM_STATE, encode, encode_one,  # noqa: E402
                         kmer_index, load_genome_table, md_table, read_fasta, revcomp, rolling_codes,
                         torch_models)

parser = argparse.ArgumentParser()
parser.add_argument("--fasta", nargs="*", default=[])
parser.add_argument("--names", nargs="*", default=None)
parser.add_argument("--ecoli-genomes", type=int, default=20, help="E. coli genomes used for V4/V5.")
parser.add_argument("--windows", type=int, default=3000)
parser.add_argument("--transformer-dir", default=os.path.join(ANALYSIS_DIR, "transformer"),
                    help="Folder with models/transformer_*.pt (e.g. analysis/experiment_4/transformer_fixed).")
parser.add_argument("--out-dir", default=os.path.join(ANALYSIS_DIR, "ai_claims"))
args = parser.parse_args()
os.makedirs(args.out_dir, exist_ok=True)
rng = np.random.default_rng(RANDOM_STATE)
report = ["# Experiment 4 - Step 10: testing the AI explanations", ""]
ladder_path = os.path.join(LADDER_DIR, "windows_L200.tsv.gz")
ladder = pd.read_csv(ladder_path, sep="\t", usecols=["split", "window_id", "kind", "seq"]) if os.path.exists(ladder_path) else None


# --------------------------------------------------
# V1: do the transformers use position?
# --------------------------------------------------

print("V1. Transformers and position ...", flush=True)
torch, nn, one_hot, SeqCNN, SeqTransformer = torch_models()
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def predict(m, codes, batch=1024):
    m.eval()
    out = []
    with torch.no_grad():
        for s in range(0, len(codes), batch):
            out.append(torch.sigmoid(m(one_hot(codes[s:s + batch]).to(device))).cpu().numpy())
    return np.concatenate(out)


v1 = []
mdir = os.path.join(args.transformer_dir, "models")
if ladder is not None and os.path.isdir(mdir):
    for task in ["tri", "tetra", "penta"]:
        for tok in ["nt", "kmer", "conv"]:
            p = os.path.join(mdir, f"transformer_{tok}_L200_{task}.pt")
            if not os.path.exists(p):
                continue
            m = SeqTransformer(200, token=tok, k=6).to(device)
            m.load_state_dict(torch.load(p, map_location=device))
            rows = {}
            for split in ["test", "train"]:
                d = ladder[(ladder["split"] == split) & ladder["kind"].isin(["real", task])]
                d = d.sample(frac=1.0, random_state=RANDOM_STATE).groupby("kind").head(args.windows)
                rows[split] = (encode(d["seq"].tolist()), (d["kind"] == "real").to_numpy())
            codes, y = rows["test"]
            s_pos = predict(m, codes)
            pos_backup = m.pos.data.clone()
            m.pos.data.zero_()
            s_nopos = predict(m, codes)
            m.pos.data.copy_(pos_backup)
            emb_norm = float(m.emb.weight.norm(dim=1).mean())
            pos_norm = float(m.pos.data[0].norm(dim=1).mean())
            ctr, ytr = rows["train"]
            v1.append({"task": f"real_vs_{task}", "tokens": tok,
                       "test_auc": roc_auc_score(y, s_pos), "test_auc_without_position": roc_auc_score(y, s_nopos),
                       "corr_with_without_position": float(np.corrcoef(s_pos, s_nopos)[0, 1]),
                       "max_abs_change": float(np.abs(s_pos - s_nopos).max()),
                       "train_auc": roc_auc_score(ytr, predict(m, ctr)),
                       "pred_sd_test": float(s_pos.std()),
                       "token_embedding_norm": emb_norm, "position_embedding_norm": pos_norm})
v1 = pd.DataFrame(v1)
v1.to_csv(os.path.join(args.out_dir, "v1_transformer_position.csv"), index=False)
report += ["## V1. Do the transformers use position? (Obs 9)", "",
           "Same test windows scored with and without positional embeddings. Correlation ~1 and equal AUC "
           "= the model ignores word order. All models were trained with a one-epoch linear warm-up.", "",
           md_table(v1, "{:.4g}") if len(v1) else "(no transformer models found)", ""]
print(v1.to_string(index=False) if len(v1) else "  no models")


# --------------------------------------------------
# V2: identical shuffles
# --------------------------------------------------

print("\nV2. Shuffles identical to their source ...", flush=True)
v2 = []
for L in (200, 500):
    p = os.path.join(LADDER_DIR, f"windows_L{L}.tsv.gz")
    if not os.path.exists(p):
        continue
    d = pd.read_csv(p, sep="\t", usecols=["window_id", "kind", "seq"])
    real = d[d["kind"] == "real"].set_index("window_id")["seq"]
    for kind in [k for k in ["mono", "di", "tri", "tetra", "penta"] if k in set(d["kind"])]:
        s = d[d["kind"] == kind].set_index("window_id")["seq"]
        same = (s == real.reindex(s.index)).to_numpy()
        v2.append({"length": L, "shuffle": kind, "windows": len(s), "identical_to_source": int(same.sum()),
                   "share_identical": float(same.mean())})
v2 = pd.DataFrame(v2)
v2.to_csv(os.path.join(args.out_dir, "v2_identical_shuffles.csv"), index=False)
report += ["## V2. Shuffles identical to their source window (Obs 2)", "",
           "An identical 'shuffle' cannot be told apart, so the share caps the possible AUC.", "",
           md_table(v2, "{:.4f}") if len(v2) else "(ladder files not found)", ""]
print(v2.to_string(index=False) if len(v2) else "  none")


# --------------------------------------------------
# V3: period control for the frame features
# --------------------------------------------------

print("\nV3. Period control (p = 2..6) ...", flush=True)


def phase_features(codes, p, max_n=4):
    """Words of length 1..max_n counted by start position mod p, sorted across the p phases per word."""
    N, L = codes.shape
    feats = []
    for n in range(1, max_n + 1):
        starts = np.arange(L - n + 1)
        val = np.zeros((N, len(starts)), dtype=np.int64)
        for j in range(n):
            val = val * 4 + codes[:, starts + j]
        phase = starts % p
        block = np.zeros((N, 4 ** n, p), dtype=np.float32)
        for ph in range(p):
            v = val[:, phase == ph]
            rows = np.repeat(np.arange(N), v.shape[1])
            np.add.at(block, (rows, v.ravel(), ph), 1)
        block.sort(axis=2)
        feats.append(block.reshape(N, -1))
    return np.concatenate(feats, axis=1)


v3 = []
if ladder is not None:
    for task in ["penta", "tetra"]:
        tr = ladder[(ladder["split"] == "train") & ladder["kind"].isin(["real", task])]
        te = ladder[(ladder["split"] == "test") & ladder["kind"].isin(["real", task])]
        tr = tr.sample(frac=1.0, random_state=RANDOM_STATE).groupby("kind").head(15000)
        ctr, cte = encode(tr["seq"].tolist()), encode(te["seq"].tolist())
        ytr, yte = (tr["kind"] == "real").to_numpy(), (te["kind"] == "real").to_numpy()
        for p in [1, 2, 3, 4, 5, 6]:
            Xtr, Xte = phase_features(ctr, p), phase_features(cte, p)
            m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=3000)).fit(Xtr, ytr)
            auc = roc_auc_score(yte, m.predict_proba(Xte)[:, 1])
            v3.append({"task": f"real_vs_{task}", "period": p, "features": Xtr.shape[1], "test_auc": auc})
            print(f"  {task} period {p}: AUC {auc:.3f}", flush=True)
v3 = pd.DataFrame(v3)
v3.to_csv(os.path.join(args.out_dir, "v3_period_control.csv"), index=False)
report += ["## V3. Is the gain specific to period 3? (Obs 3)", "",
           "Period 1 = plain 1-4-mer counts (no position). Periods 3 and 6 contain the codon period.", "",
           md_table(v3.pivot(index="period", columns="task", values="test_auc").reset_index()) if len(v3) else "(skipped)", ""]


# --------------------------------------------------
# Gene prediction for V4 / V5
# --------------------------------------------------

import pyrodigal  # noqa: E402

WORDS = ["CTAG", "GGCC", "TATA", "GATC", "CTAC", "CTTC", "CGCC", "CCAG"]


def genes_and_gaps(contigs):
    finder = pyrodigal.GeneFinder(meta=False)
    finder.train(*[s.encode() for _, s in contigs])
    genes, gaps = [], []
    for _, s in contigs:
        found = finder.find_genes(s.encode())
        iv = []
        for gnn in found:
            iv.append((gnn.begin - 1, gnn.end))
            if not (gnn.partial_begin or gnn.partial_end):
                gs = gnn.sequence()
                if len(gs) % 3 == 0 and not gs.strip("ACGT"):
                    genes.append(gs)
        iv.sort()
        cur = 0
        for b, e in iv:
            if b - cur >= 20:
                gaps.append(s[cur:b])
            cur = max(cur, e)
        if len(s) - cur >= 20:
            gaps.append(s[cur:])
    return genes, gaps


def register_counts(genes):
    """Counts of 2-, 3-, 4-mers by codon register (start position mod 3) in in-frame genes."""
    C = {k: np.zeros((3, 4 ** k)) for k in (2, 3, 4)}
    for gs in genes:
        c = encode_one(gs)
        for k in (2, 3, 4):
            v = rolling_codes(c, k)
            ok = v >= 0
            reg = np.arange(len(v)) % 3
            for r in range(3):
                m = ok & (reg == r)
                C[k][r] += np.bincount(v[m], minlength=4 ** k)
    return C


def free_counts(seqs):
    C = {k: np.zeros(4 ** k) for k in (2, 3, 4)}
    for s in seqs:
        for t in (s, revcomp(s)):
            c = encode_one(t)
            for k in (2, 3, 4):
                v = rolling_codes(c, k)
                C[k] += np.bincount(v[v >= 0], minlength=4 ** k)
    return C


def oe_free(C, w):
    a, b, mid = kmer_index(w[:3]), kmer_index(w[1:]), kmer_index(w[1:3])
    e = C[3][a] * C[3][b] / max(C[2][mid], 1)
    return C[4][kmer_index(w)] / e if e > 0 else np.nan


def oe_register(C, w, r):
    """Phase-aware Markov expectation: prefix at register r, suffix and middle at register r+1."""
    r1 = (r + 1) % 3
    a, b, mid = kmer_index(w[:3]), kmer_index(w[1:]), kmer_index(w[1:3])
    e = C[3][r][a] * C[3][r1][b] / max(C[2][r1][mid], 1)
    return (C[4][r][kmer_index(w)] / e if e > 0 else np.nan), C[4][r][kmer_index(w)], e


def codon_position_stats(genes):
    """GC at codon positions 1, 2, 3 and a phase-contrast score (mean over bases of the spread across positions)."""
    cnt = np.zeros((3, 4))
    for gs in genes:
        c = encode_one(gs)
        for pos in range(3):
            cnt[pos] += np.bincount(c[pos::3][c[pos::3] < 4], minlength=4)
    f = cnt / cnt.sum(axis=1, keepdims=True)
    gc = f[:, 1] + f[:, 2]
    return {"GC1": gc[0], "GC2": gc[1], "GC3": gc[2], "GC3_minus_GC12": gc[2] - (gc[0] + gc[1]) / 2,
            "phase_contrast": float(np.abs(f - f.mean(axis=0)).sum(axis=0).mean())}


print("\nV4/V5. Gene prediction ...", flush=True)
g = load_genome_table()
ecoli = pd.concat([g[g["split"] == "test"], g[g["split"] == "train"]]).head(args.ecoli_genomes)
eco_genes, eco_gaps = [], []
v5 = []
eco_stats = []
for i, r in enumerate(ecoli.itertuples(), 1):
    gn, gp = genes_and_gaps(list(read_fasta(r.fasta_path)))
    eco_genes += gn
    eco_gaps += gp
    if r.split == "test":
        eco_stats.append(codon_position_stats(gn))
    print(f"  E. coli {i}/{len(ecoli)}: {len(gn)} genes", flush=True)

# V4
Cg = register_counts(eco_genes)
Ci = free_counts(eco_gaps)
Ca = free_counts(eco_genes + eco_gaps)
v4 = []
for w in WORDS:
    row = {"word": w, "whole_genome_free": oe_free(Ca, w), "intergenic_free": oe_free(Ci, w)}
    for reg in range(3):
        oe, obs, exp = oe_register(Cg, w, reg)
        row[f"genes_register{reg}_phase_aware"] = oe
        row[f"genes_register{reg}_observed"] = obs
    v4.append(row)
v4 = pd.DataFrame(v4)
v4.to_csv(os.path.join(args.out_dir, "v4_word_oe_by_region.csv"), index=False)
report += ["## V4. Why is CTAG avoided? (Obs 8)", "",
           f"{len(ecoli)} E. coli genomes, {len(eco_genes):,} predicted genes, {sum(map(len, eco_gaps)):,} bp intergenic. "
           "Register r = the word starts at codon position r+1 (in-frame genes, 5'->3'). For CTAG: register 0 contains "
           "the codon CTA, register 2 the stop codon TAG, register 1 neither. Phase-aware expectation knows each "
           "register's 3-mer counts, so codon usage cancels. Intergenic: both strands, no frame.", "",
           md_table(v4[["word", "whole_genome_free", "intergenic_free", "genes_register0_phase_aware",
                        "genes_register1_phase_aware", "genes_register2_phase_aware"]], "{:.3f}"), ""]
print(v4[["word", "whole_genome_free", "intergenic_free", "genes_register0_phase_aware",
          "genes_register1_phase_aware", "genes_register2_phase_aware"]].to_string(index=False))

# V5
tr_path = os.path.join(ANALYSIS_DIR, "unseen_genomes", "results.csv")
names = args.names if args.names and len(args.names) == len(args.fasta) else \
    [os.path.basename(f).split(".")[0] for f in args.fasta]
if args.fasta and os.path.exists(tr_path):
    tr = pd.read_csv(tr_path)
    es = pd.DataFrame(eco_stats).mean().to_dict()
    es["genome"] = "E. coli (20 test genomes)"
    v5.append(es)
    for name, f in zip(names, args.fasta):
        gn, _ = genes_and_gaps(list(read_fasta(f)))
        st = codon_position_stats(gn)
        st["genome"] = name
        v5.append(st)
        print(f"  {name}: {len(gn)} genes, GC3-GC12 {st['GC3_minus_GC12']:.3f}", flush=True)
    v5 = pd.DataFrame(v5)
    for task in ["real_vs_penta", "real_vs_tetra"]:
        a = tr[(tr["task"] == task) & (tr["model"] == "CNN")].set_index("genome")["auc"]
        v5[f"cnn_auc_{task.replace('real_vs_', '')}"] = v5["genome"].map(a)
    gc_map = tr.drop_duplicates("genome").set_index("genome")["gc"]
    v5["genome_gc"] = v5["genome"].map(gc_map)
    v5.to_csv(os.path.join(args.out_dir, "v5_periodicity_vs_transfer.csv"), index=False)
    cors = []
    for x in ["GC3_minus_GC12", "phase_contrast", "genome_gc", "GC3"]:
        for ycol in ["cnn_auc_penta", "cnn_auc_tetra"]:
            d = v5[[x, ycol]].dropna()
            rho, pv = stats.spearmanr(d[x], d[ycol])
            cors.append({"predictor": x, "cnn_auc": ycol, "spearman_rho": rho, "p": pv, "genomes": len(d)})
    cors = pd.DataFrame(cors)
    report += ["## V5. Does CNN transfer track codon-position signal? (Obs 10)", "",
               md_table(v5[["genome", "genome_gc", "GC1", "GC2", "GC3", "GC3_minus_GC12", "phase_contrast",
                            "cnn_auc_penta", "cnn_auc_tetra"]], "{:.3f}"), "",
               "Spearman correlations (7 genomes, so only large effects are detectable):", "",
               md_table(cors, "{:.3f}"), ""]
    print(v5.to_string(index=False))
    print(cors.to_string(index=False))
else:
    report += ["## V5. Skipped (pass --fasta for the other species; needs step 08 results).", ""]


# --------------------------------------------------
# V6: codon boxes vs synonymy
# --------------------------------------------------

cs_path = os.path.join(ANALYSIS_DIR, "embeddings", "codon_similarity.csv")
if os.path.exists(cs_path):
    cs = pd.read_csv(cs_path)
    cs["same_first_two_letters"] = cs["codon_a"].str[:2] == cs["codon_b"].str[:2]
    cols = [c for c in ["cos_codon", "cos_within_gene", "cos_across_genes", "cos_genome_k3"] if c in cs]
    v6 = cs.groupby(["synonymous", "same_first_two_letters"])[cols].mean().reset_index()
    v6.insert(2, "pairs", cs.groupby(["synonymous", "same_first_two_letters"]).size().to_numpy())
    v6.to_csv(os.path.join(args.out_dir, "v6_codon_boxes.csv"), index=False)
    report += ["## V6. Codon embeddings: synonymy or codon boxes? (Obs 6)", "",
               "Mean centred cosine. Synonymous pairs that do NOT share their first two letters are the 6-codon "
               "families' cross-box pairs (Leu TTR/CTN, Ser TCN/AGY, Arg CGN/AGR).", "", md_table(v6), ""]

with open(os.path.join(args.out_dir, "report.md"), "w") as fh:
    fh.write("\n".join(report))
print(f"\nOutputs written to {args.out_dir}/")
