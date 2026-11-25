"""
Experiment 3 - Step 01: Real vs shuffled DNA windows
====================================================

Question for Experiment 3
    Does genomic DNA carry ordered structure beyond its low-order statistics?
    A model is asked to tell a real window from a shuffled copy of it:
        mono : mononucleotide shuffle  (keeps A/C/G/T counts; destroys all order)
        di   : dinucleotide shuffle    (keeps every 2-mer count exactly;
                                        destroys order above 2-mers)
    Every genome contributes real AND shuffled windows, so lab, platform and
    lineage cancel out by design. Splits are still by genome (Experiment 1's
    80/20 genome split), so test genomes are never seen in training.

This script
    For each genome and each window length L, samples N random windows that
    contain only A/C/G/T (no N, no contig crossing), then writes the real window
    plus one mono and one di shuffle of it.

Inputs
    data/processed/experiment_1/{train,test}/window_inventory_by_genome.csv
    (fasta_path column; split = Experiment 1 train/test)

Outputs (data/processed/experiment_3/)   <- add to .gitignore (large)
    windows_L{L}.tsv.gz      columns: sample_id, label, split, window_id,
                             contig_id, start, length, kind, seq
    build_log.csv            windows written per genome x length

Run from the repository root:
    python scripts/experiment_3/01_build_shuffle_dataset.py
    python scripts/experiment_3/01_build_shuffle_dataset.py --lengths 200 1000 --per-genome 300 200
    python scripts/experiment_3/01_build_shuffle_dataset.py --selftest
"""

import argparse
import gzip
import os
import sys

import numpy as np
import pandas as pd

# --------------------------------------------------
# Configuration
# --------------------------------------------------

INVENTORY_DIR = "data/processed/experiment_1"
SPLITS = ["train", "test"]
OUTPUT_DIR = "data/processed/experiment_3"
RANDOM_STATE = 42

DEFAULT_LENGTHS = [200, 1000, 5000]
DEFAULT_PER_GENOME = [500, 300, 100]     # windows per genome for each length

parser = argparse.ArgumentParser()
parser.add_argument("--lengths", type=int, nargs="+", default=DEFAULT_LENGTHS)
parser.add_argument("--per-genome", type=int, nargs="+", default=DEFAULT_PER_GENOME)
parser.add_argument("--orders", type=int, nargs="+", default=[1, 2],
                    help="Shuffle orders to write (1=mono, 2=di, 3=tri, 4=tetra, 5=penta).")
parser.add_argument("--region", choices=["all", "coding", "intergenic"], default="all",
                    help="Sample windows anywhere (all), only fully inside predicted genes (coding), "
                         "or only fully between genes (intergenic). Needs step 05's regions file.")
parser.add_argument("--regions-file", default="data/processed/experiment_3/genes/regions.csv.gz")
parser.add_argument("--max-gene-bp", type=int, default=12000,
                    help="Drop predicted genes longer than this (the longest real E. coli genes are ~10 kb; "
                         "longer predictions are assembly artefacts).")
parser.add_argument("--max-intergenic-bp", type=int, default=1500,
                    help="Drop intergenic stretches longer than this (very long gaps usually hide "
                         "genes Prodigal missed, e.g. pseudogenes, IS elements).")
parser.add_argument("--out-dir", default=None,
                    help="Output folder (default data/processed/experiment_3).")
parser.add_argument("--selftest", action="store_true",
                    help="Only verify the shuffles preserve their statistics, then exit.")
args = parser.parse_args()

if len(args.lengths) != len(args.per_genome):
    sys.exit("--lengths and --per-genome must have the same number of values.")

rng = np.random.default_rng(RANDOM_STATE)
if args.out_dir:
    OUTPUT_DIR = args.out_dir


# --------------------------------------------------
# Shuffles
# --------------------------------------------------

def mono_shuffle(seq, rng):
    arr = np.frombuffer(seq.encode(), dtype=np.uint8).copy()
    rng.shuffle(arr)
    return arr.tobytes().decode()


def di_shuffle(seq, rng):
    """
    Dinucleotide-preserving shuffle (Altschul & Erikson 1985; Kandel et al. 1996).
    Treat the sequence as an Eulerian path in the graph of nucleotides with one
    edge per adjacent pair. Pick a random 'last exit' edge for every vertex such
    that those edges form a tree pointing to the final nucleotide, shuffle the
    other edges, and walk. Output has exactly the same 2-mer counts, the same
    first and last letter, and is a uniform random draw among such sequences.
    """
    n = len(seq)
    if n < 3:
        return seq
    first, last = seq[0], seq[-1]
    edges = {}
    for a, b in zip(seq[:-1], seq[1:]):
        edges.setdefault(a, []).append(b)

    vertices = [v for v in edges if v != last]
    while True:
        last_edge = {v: edges[v][rng.integers(len(edges[v]))] for v in vertices}
        ok = True
        for v in vertices:                      # every vertex must reach `last`
            seen, u = set(), v
            while u != last:
                if u in seen:
                    ok = False
                    break
                seen.add(u)
                u = last_edge[u]
            if not ok:
                break
        if ok:
            break

    order = {}
    for v, outs in edges.items():
        outs = list(outs)
        if v in last_edge:
            outs.remove(last_edge[v])           # remove one copy
            rng.shuffle(outs)
            outs.append(last_edge[v])
        else:
            rng.shuffle(outs)
        order[v] = outs

    pos = {v: 0 for v in order}
    out = [first]
    u = first
    for _ in range(n - 1):
        nxt = order[u][pos[u]]
        pos[u] += 1
        out.append(nxt)
        u = nxt
    return "".join(out)


def klet_shuffle(seq, k, rng):
    """
    Uniform random sequence with exactly the same k-mer counts as `seq`
    (k-let shuffle; Kandel et al. 1996, as in uShuffle, Jiang et al. 2008).
    Vertices are (k-1)-mers, one edge per overlapping k-mer. A random spanning
    arborescence of 'last exit' edges pointing at the final (k-1)-mer is drawn
    with Wilson's loop-erased random walk; the other edges are shuffled and the
    Eulerian path is walked. k=1 is a plain permutation.
    """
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

    # Wilson's algorithm: random out-edge per vertex, loop-erased walks to `end`.
    in_tree = {end}
    nxt = {}
    for v in edges:
        u = v
        while u not in in_tree:
            outs = edges[u]
            nxt[u] = int(rng.integers(len(outs)))       # index of chosen last edge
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


ORDER_NAMES = {1: "mono", 2: "di", 3: "tri", 4: "tetra", 5: "penta", 6: "hexa"}


def kmer_counts(seq, k):
    c = {}
    for i in range(len(seq) - k + 1):
        c[seq[i:i + k]] = c.get(seq[i:i + k], 0) + 1
    return c


def selftest():
    t_rng = np.random.default_rng(0)
    for trial in range(200):
        L = int(t_rng.integers(3, 400))
        s = "".join(t_rng.choice(list("ACGT"), size=L, p=[0.4, 0.1, 0.1, 0.4]))
        m = mono_shuffle(s, t_rng)
        d = di_shuffle(s, t_rng)
        assert len(m) == L and len(d) == L
        assert kmer_counts(m, 1) == kmer_counts(s, 1), "mono shuffle changed base counts"
        assert kmer_counts(d, 2) == kmer_counts(s, 2), "di shuffle changed 2-mer counts"
        assert d[0] == s[0] and d[-1] == s[-1], "di shuffle changed end letters"
    for trial in range(300):
        k = int(t_rng.integers(1, 6))
        L = int(t_rng.integers(k + 2, 600))
        s = "".join(t_rng.choice(list("ACGT"), size=L, p=[0.4, 0.1, 0.1, 0.4]))
        d = klet_shuffle(s, k, t_rng)
        assert len(d) == L and kmer_counts(d, k) == kmer_counts(s, k), f"k-let shuffle k={k} failed"
    s = "ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGTAACGGTGCGGGCTGA" * 20
    d = di_shuffle(s, t_rng)
    assert d != s and kmer_counts(d, 2) == kmer_counts(s, 2)
    print("Selftest passed: mono/di keep 1-/2-mer counts; k-let shuffles keep k-mer counts "
          "(k=1..5, 300 random cases).")


selftest()
if args.selftest:
    sys.exit(0)


# --------------------------------------------------
# FASTA reading and window sampling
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


def region_pieces(contigs, intervals):
    """Cut contigs into the allowed region pieces: [(contig_id, offset, subsequence)]."""
    seqs = dict(contigs)
    return [(cid, int(a), seqs[cid][int(a):int(b)]) for cid, a, b in intervals if cid in seqs]


def sample_windows(contigs, L, n, rng, max_tries_factor=50, offsets=None):
    """Random windows of length L inside one contig (or one region piece), A/C/G/T only.
    `offsets` (same order as contigs) shifts reported starts back to contig coordinates."""
    if offsets is None:
        offsets = [0] * len(contigs)
    usable = [(cid, s, off) for (cid, s), off in zip(contigs, offsets) if len(s) >= L]
    if not usable:
        return []
    lengths = np.array([len(s) - L + 1 for _, s, _ in usable], dtype=float)
    probs = lengths / lengths.sum()
    out, seen, tries = [], set(), 0
    while len(out) < n and tries < n * max_tries_factor:
        tries += 1
        ci = rng.choice(len(usable), p=probs)
        cid, s, off = usable[ci]
        start = int(rng.integers(0, len(s) - L + 1))
        if (cid, off + start) in seen:
            continue
        w = s[start:start + L]
        if w.strip("ACGT"):                     # contains a non-ACGT symbol
            continue
        seen.add((cid, off + start))
        out.append((cid, off + start, w))
    return out


# --------------------------------------------------
# Build
# --------------------------------------------------

inv = pd.concat(
    [pd.read_csv(os.path.join(INVENTORY_DIR, s, "window_inventory_by_genome.csv")).assign(split=s)
     for s in SPLITS],
    ignore_index=True,
)[["sample_id", "label", "split", "fasta_path"]].sort_values("sample_id").reset_index(drop=True)

missing = [p for p in inv["fasta_path"] if not os.path.exists(p)]
if missing:
    sys.exit(f"ERROR: {len(missing)} FASTA files missing, e.g. {missing[:2]}")

region_map = {}
if args.region != "all":
    if not os.path.exists(args.regions_file):
        sys.exit(f"ERROR: {args.regions_file} not found. Run 05_annotate_genes.py first.")
    reg = pd.read_csv(args.regions_file)
    reg = reg[reg["kind"] == args.region]
    cap = args.max_gene_bp if args.region == "coding" else args.max_intergenic_bp
    too_long = (reg["end"] - reg["start"]) > cap
    print(f"Dropping {int(too_long.sum())} {args.region} regions longer than {cap} bp "
          f"({(reg.loc[too_long, 'end'] - reg.loc[too_long, 'start']).sum() / max(1, (reg['end'] - reg['start']).sum()):.1%} of {args.region} bp)",
          flush=True)
    reg = reg[~too_long]
    region_map = {sid: list(zip(g["contig_id"].astype(str), g["start"], g["end"]))
                  for sid, g in reg.groupby("sample_id")}
    print(f"Region: {args.region} ({len(reg)} regions across {len(region_map)} genomes)", flush=True)

os.makedirs(OUTPUT_DIR, exist_ok=True)
print(f"Genomes: {len(inv)} ({inv['split'].value_counts().to_dict()}); "
      f"lengths {args.lengths}; windows per genome {args.per_genome}", flush=True)

handles = {L: gzip.open(os.path.join(OUTPUT_DIR, f"windows_L{L}.tsv.gz"), "wt")
           for L in args.lengths}
for fh in handles.values():
    fh.write("sample_id\tlabel\tsplit\twindow_id\tcontig_id\tstart\tlength\tkind\tseq\n")

log_rows = []
for gi, r in inv.iterrows():
    contigs = list(read_fasta(r["fasta_path"]))
    offsets = None
    if args.region != "all":
        pieces = region_pieces(contigs, region_map.get(r["sample_id"], []))
        contigs = [(cid, sub) for cid, _, sub in pieces]
        offsets = [off for _, off, _ in pieces]
    for L, n in zip(args.lengths, args.per_genome):
        wins = sample_windows(contigs, L, n, rng, offsets=offsets)
        fh = handles[L]
        for wi, (cid, start, w) in enumerate(wins):
            wid = f"{r['sample_id']}_L{L}_{wi:04d}"
            base = f"{r['sample_id']}\t{r['label']}\t{r['split']}\t{wid}\t{cid}\t{start}\t{L}"
            fh.write(f"{base}\treal\t{w}\n")
            for o in args.orders:
                fh.write(f"{base}\t{ORDER_NAMES[o]}\t{klet_shuffle(w, o, rng)}\n")
        log_rows.append({"sample_id": r["sample_id"], "split": r["split"], "length": L,
                         "requested": n, "written": len(wins)})
    print(f"  [{gi + 1:3d}/{len(inv)}] {r['sample_id']}: "
          + ", ".join(f"L{L}={x['written']}" for L, x in
                      zip(args.lengths, log_rows[-len(args.lengths):])), flush=True)

for fh in handles.values():
    fh.close()

log = pd.DataFrame(log_rows)
log.to_csv(os.path.join(OUTPUT_DIR, "build_log.csv"), index=False)

print(f"\n=== Windows written (real windows; each also has shuffles: {[ORDER_NAMES[o] for o in args.orders]}) ===")
print(log.pivot_table(index="split", columns="length", values="written", aggfunc="sum").to_string())
short = log[log["written"] < log["requested"]]
if len(short):
    print(f"\n{len(short)} genome x length combinations got fewer windows than requested "
          f"(short contigs or N-rich assemblies). See build_log.csv.")
print(f"\nOutputs written to {OUTPUT_DIR}/")
