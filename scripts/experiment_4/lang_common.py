"""
Experiment 4 - shared helpers (imported by the numbered scripts in this folder)
================================================================================

Sequence encoding, k-mer counting (canonical or strand-specific, dense or sparse),
FASTA reading, window sampling, k-let shuffles, metadata loading, evaluation,
plot styling and the two sequence models (CNN copied from Experiment 3 so its
saved weights load unchanged, plus a small transformer).

Not meant to be run on its own:  python scripts/experiment_4/lang_common.py --selftest
runs the unit checks.
"""

import os
import sys

import numpy as np
import pandas as pd

RANDOM_STATE = 42

# --------------------------------------------------
# Paths (all relative to the repository root)
# --------------------------------------------------

INVENTORY_DIR = "data/processed/experiment_1"
LINEAGE_TABLE = "analysis/experiment_2/lineage/lineage_table.csv"
MANIFEST = "data/metadata/ecoli/ecoli_100_manifest.csv"
CORPUS_DIR = "data/processed/experiment_4"
LADDER_DIR = "data/processed/experiment_3/ladder"
EXP3_CNN_DIR = "analysis/experiment_3/cnn"
ANALYSIS_DIR = "analysis/experiment_4"

ORDER_NAMES = {1: "mono", 2: "di", 3: "tri", 4: "tetra", 5: "penta", 6: "hexa"}

# --------------------------------------------------
# Plot style (same palette as Experiment 3)
# --------------------------------------------------

COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#9b5fd0", "#d6a32a", "#d0457a", "#4bb8c9", "#7a7a72"]
INK, INK2, MUTED, GRID, AXIS, SURFACE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"


def get_plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def style_ax(ax, grid_axis="y"):
    ax.set_facecolor(SURFACE)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(AXIS)
    ax.tick_params(colors=MUTED, labelcolor=INK2, labelsize=9)
    if grid_axis:
        ax.grid(True, axis=grid_axis, color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)


def md_table(frame, floatfmt="{:.3f}"):
    cols = [str(c) for c in frame.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in frame.iterrows():
        cells = []
        for v in r:
            if isinstance(v, (float, np.floating)):
                cells.append("" if np.isnan(v) else floatfmt.format(v))
            else:
                cells.append(str(v))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


# --------------------------------------------------
# Encoding and k-mers
# --------------------------------------------------

LUT = np.full(256, 255, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT[_ch] = _i


def encode_one(seq):
    """str -> uint8 codes (A0 C1 G2 T3, anything else 255)."""
    return LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]


def encode(seqs):
    """Equal-length A/C/G/T strings -> (N, L) uint8."""
    arr = np.frombuffer("".join(seqs).encode(), dtype=np.uint8)
    codes = LUT[arr].reshape(len(seqs), -1)
    if (codes == 255).any():
        raise ValueError("Non-ACGT symbol in input.")
    return codes


def decode_kmer(code, k):
    return "".join("ACGT"[(int(code) >> (2 * (k - 1 - j))) & 3] for j in range(k))


def kmer_index(word):
    v = 0
    for ch in word:
        v = v * 4 + "ACGT".index(ch)
    return v


def revcomp(word):
    return word[::-1].translate(str.maketrans("ACGT", "TGCA"))


def canonical_map(k):
    """Return (canon, cols): canon[i] = min(i, rc(i)); cols = sorted unique canonical indices."""
    n = 4 ** k
    idx = np.arange(n)
    digits = np.array([(idx // 4 ** (k - 1 - j)) % 4 for j in range(k)])
    rc_digits = 3 - digits[::-1]
    rc = (rc_digits * (4 ** np.arange(k - 1, -1, -1))[:, None]).sum(axis=0)
    canon = np.minimum(idx, rc)
    cols = np.unique(canon)
    return canon, cols


def rolling_codes(codes_1d, k):
    """k-mer integer codes for every position of a 1-D code array; -1 where a k-mer has a non-ACGT base."""
    n = len(codes_1d) - k + 1
    if n <= 0:
        return np.empty(0, dtype=np.int64)
    c = codes_1d.astype(np.int64)
    bad = (codes_1d == 255).astype(np.int64)
    val = np.zeros(n, dtype=np.int64)
    badc = np.zeros(n, dtype=np.int64)
    for j in range(k):
        val = val * 4 + np.where(c[j:j + n] == 255, 0, c[j:j + n])
        badc += bad[j:j + n]
    val[badc > 0] = -1
    return val


def count_kmers_1d(codes_1d, k):
    """Strand-specific counts (length 4^k) for one sequence."""
    v = rolling_codes(codes_1d, k)
    v = v[v >= 0]
    return np.bincount(v, minlength=4 ** k)


def window_kmer_matrix(codes2d, k, canonical=True, sparse=None, stride=1, dtype=np.float32):
    """
    Counts for equal-length windows (N, L) -> (N, V) matrix.
    canonical: merge each k-mer with its reverse complement (columns = canonical words).
    sparse: return scipy CSR (default: sparse when 4^k > 1024).
    stride: 1 = overlapping k-mers; k = non-overlapping words.
    Returns (matrix, words).
    """
    from scipy import sparse as sp
    N, L = codes2d.shape
    starts = np.arange(0, L - k + 1, stride)
    val = np.zeros((N, len(starts)), dtype=np.int64)
    for j in range(k):
        val = val * 4 + codes2d[:, starts + j].astype(np.int64)
    if canonical:
        canon, cols = canonical_map(k)
        remap = np.full(4 ** k, -1, dtype=np.int64)
        remap[cols] = np.arange(len(cols))
        val = remap[canon[val]]
        words = [decode_kmer(c, k) for c in cols]
    else:
        words = [decode_kmer(c, k) for c in range(4 ** k)]
    V = len(words)
    if sparse is None:
        sparse = (4 ** k) > 1024
    rows = np.repeat(np.arange(N), val.shape[1])
    m = sp.csr_matrix((np.ones(val.size, dtype=dtype), (rows, val.ravel())), shape=(N, V))
    m.sum_duplicates()
    return (m if sparse else m.toarray()), words


def tokenize(seq, k, stride=None, offset=0):
    """Sequence -> list of k-letter words (stride defaults to k: non-overlapping 'words')."""
    stride = stride or k
    return [seq[i:i + k] for i in range(offset, len(seq) - k + 1, stride)]


# --------------------------------------------------
# FASTA, windows, shuffles (from Experiment 3 step 01)
# --------------------------------------------------

def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks).upper()


def sample_windows(contigs, L, n, rng, max_tries_factor=50):
    """Random windows of length L inside one contig, A/C/G/T only."""
    usable = [(cid, s) for cid, s in contigs if len(s) >= L]
    if not usable:
        return []
    lengths = np.array([len(s) - L + 1 for _, s in usable], dtype=float)
    probs = lengths / lengths.sum()
    out, seen, tries = [], set(), 0
    while len(out) < n and tries < n * max_tries_factor:
        tries += 1
        ci = rng.choice(len(usable), p=probs)
        cid, s = usable[ci]
        start = int(rng.integers(0, len(s) - L + 1))
        if (cid, start) in seen:
            continue
        w = s[start:start + L]
        if w.strip("ACGT"):
            continue
        seen.add((cid, start))
        out.append((cid, start, w))
    return out


def mono_shuffle(seq, rng):
    arr = np.frombuffer(seq.encode(), dtype=np.uint8).copy()
    rng.shuffle(arr)
    return arr.tobytes().decode()


def klet_shuffle(seq, k, rng):
    """Uniform random sequence with exactly the same k-mer counts (Wilson / Euler path, as uShuffle)."""
    if k == 1:
        return mono_shuffle(seq, rng)
    n = len(seq)
    if n <= k:
        return seq
    m = k - 1
    start, end = seq[:m], seq[n - m:]
    edges = {}
    for i in range(n - m):
        edges.setdefault(seq[i:i + m], []).append(seq[i + 1:i + 1 + m])
    in_tree = {end}
    nxt = {}
    for v in edges:
        u = v
        while u not in in_tree:
            outs = edges[u]
            nxt[u] = int(rng.integers(len(outs)))
            u = outs[nxt[u]]
        u = v
        while u not in in_tree:
            in_tree.add(u)
            u = edges[u][nxt[u]]
    order = {}
    for v, outs in edges.items():
        outs = list(outs)
        if v != end:
            last = outs.pop(nxt[v])
            rng.shuffle(outs)
            outs.append(last)
        else:
            rng.shuffle(outs)
        order[v] = outs
    pos = {v: 0 for v in order}
    out = [start]
    u = start
    for _ in range(n - m):
        w = order[u][pos[u]]
        pos[u] += 1
        out.append(w[-1])
        u = w
    return "".join(out)


# --------------------------------------------------
# Metadata
# --------------------------------------------------

def load_genome_table():
    """
    One row per genome: sample_id, label (HP/NHP), split (train/test), fasta_path,
    project (BioProject) and phylogroup when the Experiment 2 lineage table exists.
    """
    parts = []
    for s in ["train", "test"]:
        p = os.path.join(INVENTORY_DIR, s, "window_inventory_by_genome.csv")
        if not os.path.exists(p):
            sys.exit(f"ERROR: {p} not found. Run Experiment 1 step 02 first (from the repository root).")
        parts.append(pd.read_csv(p).assign(split=s))
    g = pd.concat(parts, ignore_index=True)[["sample_id", "label", "split", "fasta_path"]]
    if os.path.exists(LINEAGE_TABLE):
        lin = pd.read_csv(LINEAGE_TABLE)[["sample_id", "project", "phylogroup"]]
        g = g.merge(lin, on="sample_id", how="left")
    else:
        man = pd.read_csv(MANIFEST, usecols=["midsem_id", "bioproject_accession"]).rename(
            columns={"midsem_id": "sample_id", "bioproject_accession": "project"})
        g = g.merge(man, on="sample_id", how="left")
        g["phylogroup"] = "unknown"
    g["project"] = g["project"].fillna("unknown")
    g["phylogroup"] = g["phylogroup"].fillna("unknown")
    return g.sort_values("sample_id").reset_index(drop=True)


# --------------------------------------------------
# Evaluation helpers
# --------------------------------------------------

def bootstrap_auc_ci(y, s, groups, rng, n_boot=200):
    """95% CI for ROC-AUC, resampling groups (genomes) with replacement."""
    from sklearn.metrics import roc_auc_score
    uniq = np.unique(groups)
    pos = {g: np.where(groups == g)[0] for g in uniq}
    vals = []
    for _ in range(n_boot):
        ix = np.concatenate([pos[g] for g in rng.choice(uniq, size=len(uniq), replace=True)])
        if len(np.unique(y[ix])) == 2:
            vals.append(roc_auc_score(y[ix], s[ix]))
    if not vals:
        return np.nan, np.nan
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(lo), float(hi)


# --------------------------------------------------
# Genetic code (for the codon-embedding test)
# --------------------------------------------------

_BASES = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
GENETIC_CODE = {a + b + c: _AA[16 * i + 4 * j + l]
                for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for l, c in enumerate(_BASES)}
AA_CLASS = {**{a: "hydrophobic" for a in "AVLIMFWC"}, **{a: "polar" for a in "STNQYGP"},
            **{a: "positive" for a in "KRH"}, **{a: "negative" for a in "DE"}, "*": "stop"}


# --------------------------------------------------
# Sequence models
# --------------------------------------------------

def torch_models():
    """Import torch lazily and return (torch, nn, one_hot, SeqCNN, SeqTransformer)."""
    import torch
    import torch.nn as nn

    def one_hot(codes_batch, rc_mask=None):
        c = torch.as_tensor(codes_batch, dtype=torch.long)
        if rc_mask is not None and np.asarray(rc_mask).any():
            m = torch.as_tensor(np.asarray(rc_mask))
            c[m] = 3 - c[m].flip(dims=[1])
        return nn.functional.one_hot(c, 4).permute(0, 2, 1).float()

    class SeqCNN(nn.Module):
        """Identical to Experiment 3 step 03 so saved weights load."""

        def __init__(self, channels=64, width=9):
            super().__init__()
            self.convs = nn.Sequential(
                nn.Conv1d(4, channels, width, padding="same"), nn.ReLU(),
                nn.Conv1d(channels, channels, width, padding="same", dilation=2), nn.ReLU(),
                nn.Conv1d(channels, channels, width, padding="same", dilation=4), nn.ReLU(),
            )
            self.drop = nn.Dropout(0.2)
            self.head = nn.Linear(2 * channels, 1)

        def embed(self, x):
            h = self.convs(x)
            return torch.cat([h.amax(dim=2), h.mean(dim=2)], dim=1)

        def forward(self, x):
            return self.head(self.drop(self.embed(x))).squeeze(1)

    class SeqTransformer(nn.Module):
        """
        Small transformer encoder over a DNA window.
        token="nt": one token per nucleotide (vocab 4).
        token="kmer": one token per overlapping k-mer (vocab 4^k; default k = 6), as in DNABERT.
        token="conv": one convolutional layer (width 9) before attention (hybrid; no token table used).
        Learned positional embeddings; mean + max pooling; linear head.
        Input is the same one-hot (B, 4, L) tensor the CNN uses.
        """

        def __init__(self, L, token="nt", k=6, d=64, heads=4, layers=4, ff=128, dropout=0.1, emb_std=None):
            super().__init__()
            self.token, self.k = token, k
            vocab = 4 if token in ("nt", "conv") else 4 ** k
            n_tok = L - k + 1 if token == "kmer" else L
            self.emb = nn.Embedding(vocab, d)
            # token="conv": a convolutional stem (one layer, width 9) turns the one-hot sequence into
            # local features before attention - the usual fix when attention alone cannot find local order
            self.stem = nn.Sequential(nn.Conv1d(4, d, 9, padding="same"), nn.ReLU()) if token == "conv" else None
            if emb_std is not None:
                # PyTorch initialises token embeddings with std 1 but positions here with std 0.02, so
                # positions start ~50x weaker than tokens. emb_std=0.02 puts both on the same scale.
                nn.init.normal_(self.emb.weight, std=emb_std)
            self.pos = nn.Parameter(torch.zeros(1, n_tok, d))
            nn.init.normal_(self.pos, std=0.02)
            layer = nn.TransformerEncoderLayer(d, heads, ff, dropout, batch_first=True, norm_first=True)
            self.enc = nn.TransformerEncoder(layer, layers)
            self.norm = nn.LayerNorm(d)
            self.drop = nn.Dropout(0.2)
            self.head = nn.Linear(2 * d, 1)
            self.register_buffer("powers", 4 ** torch.arange(k - 1, -1, -1))

        def tokens(self, x):
            c = x.argmax(dim=1)                                # (B, L) nucleotide codes
            if self.token == "nt":
                return c
            w = c.unfold(1, self.k, 1)                         # (B, L-k+1, k)
            return (w * self.powers).sum(-1)

        def embed(self, x):
            if self.stem is not None:
                h = self.stem(x).transpose(1, 2) + self.pos
            else:
                h = self.emb(self.tokens(x)) + self.pos
            h = self.norm(self.enc(h))
            return torch.cat([h.mean(dim=1), h.amax(dim=1)], dim=1)

        def forward(self, x):
            return self.head(self.drop(self.embed(x))).squeeze(1)

    return torch, nn, one_hot, SeqCNN, SeqTransformer


# --------------------------------------------------
# Self-test
# --------------------------------------------------

def _selftest():
    rng = np.random.default_rng(0)
    s = "".join(rng.choice(list("ACGT"), 500))
    c = encode_one(s)
    for k in (1, 3, 6):
        direct = {}
        for i in range(len(s) - k + 1):
            direct[s[i:i + k]] = direct.get(s[i:i + k], 0) + 1
        cnt = count_kmers_1d(c, k)
        assert all(cnt[kmer_index(w)] == n for w, n in direct.items()), k
        assert cnt.sum() == len(s) - k + 1
        m, words = window_kmer_matrix(c[None, :], k, canonical=True, sparse=False)
        canon_direct = {}
        for w, n in direct.items():
            cw = min(w, revcomp(w))
            canon_direct[cw] = canon_direct.get(cw, 0) + n
        assert all(m[0, words.index(w)] == n for w, n in canon_direct.items()), k
    s2 = s[:10] + "N" + s[11:]
    assert count_kmers_1d(encode_one(s2), 3).sum() == len(s) - 2 - 3
    m, words = window_kmer_matrix(c[None, :], 3, canonical=False, sparse=False, stride=3)
    assert m.sum() == len(tokenize(s, 3))
    for k in range(1, 6):
        t = klet_shuffle(s, k, rng)
        assert np.array_equal(count_kmers_1d(encode_one(t), k), count_kmers_1d(c, k))
    assert GENETIC_CODE["ATG"] == "M" and GENETIC_CODE["TAA"] == "*" and GENETIC_CODE["GGC"] == "G"
    assert sum(1 for v in GENETIC_CODE.values() if v == "L") == 6
    print("lang_common selftest passed.")


if __name__ == "__main__" and "--selftest" in sys.argv:
    _selftest()
