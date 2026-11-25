"""
Experiment 3 - Step 06: Which words carry the order between genes?
==================================================================

Step 04 on the region piles showed that, between genes, strand-specific
8-mer counts recover ~90% of the CNN's advantage over 6-mer counts, while
reading-frame features are near chance. This step names those 8-mers.

Method (no model needed; a direct count)
    For every 8-mer, count its occurrences in REAL windows and in their
    4-LET SHUFFLED copies. A 4-let shuffle keeps every 4-mer count exactly,
    so the shuffled count is what 4-mer statistics alone predict. Words
    much more common in real DNA are order beyond 4-mers.
        enrichment = log2((real + 1) / (shuffled + 1))
    An 8-mer and its reverse complement are merged (between genes, motifs
    face either way because neighbouring genes do). Words seen fewer than
    MIN_COUNT times in real DNA are ignored.

    Each top word is checked against known E. coli sequence elements, on
    both strands: it matches when it contains a short motif, or when it
    lies inside a longer consensus.

Inputs
    data/processed/experiment_3/{intergenic,coding}/windows_L200.tsv.gz  (with 'tetra' shuffles)

Outputs (analysis/experiment_3/motifs/)
    enrichment_{region}.csv     every 8-mer pair: counts, enrichment, motif match
    top_{region}.csv            top N enriched pairs
    motif_summary.csv           per region: how many of the top N match each motif family
    report.md

Run from the repository root:
    python scripts/experiment_3/06_intergenic_motifs.py
    python scripts/experiment_3/06_intergenic_motifs.py --top 40 --length 100
"""

import argparse
import os

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("--length", type=int, default=200)
parser.add_argument("--shuffle", default="tetra", help="Shuffle to compare against (default tetra).")
parser.add_argument("--top", type=int, default=30)
parser.add_argument("--min-count", type=int, default=30)
parser.add_argument("--regions", nargs="+", default=["intergenic", "coding"])
parser.add_argument("--data-root", default="data/processed/experiment_3")
parser.add_argument("--out-dir", default="analysis/experiment_3/motifs")
args = parser.parse_args()
os.makedirs(args.out_dir, exist_ok=True)

K = 8

# Known E. coli elements (literal variants; degenerate positions expanded where short).
# Short motifs (<= 8): matched if the 8-mer CONTAINS them.
# Long consensus (> 8): matched if the 8-mer LIES INSIDE them.
MOTIFS = {
    "Shine-Dalgarno (RBS)": ["AGGAGG", "GGAGG", "AGGAG", "GAGGT"],
    "Promoter -10 box": ["TATAAT", "TATACT", "TAAAAT"],
    "Promoter -35 box": ["TTGACA", "TTGACT", "TTGAAA"],
    "Terminator poly-T": ["TTTTTTT"],
    "Chi site": ["GCTGGTGG"],
    "REP palindrome": ["GCCGGATGCGGCGTGAACGCCTTATCCGGCCTAC", "GCCTGATGCGACGCTTGCGCGTCTTATCAGGCCTAC",
                       "GCCGGATGGCGGCGTAAACGCCTTATCCGGCCTAC", "GTAGGCCGGATAAGGCGTTCACGCCGCATCCGGC"],
    "ERIC": ["ATGTAAGCTCCTGGGGATTCAC", "GTGAATCCCCAGGAGCTTACAT"],
    # tRNA genes are not predicted by Prodigal (protein genes only), so they fall in the
    # "between genes" pile. Bacterial tRNA arm consensuses, with common variants:
    "tRNA D-arm": ["TAGCTCAGTTGGTAGAGCAC", "TAGCTCAGTTGGTAGAGCAG", "TAGCTCAGTCGGTAGAGCA",
                   "TAGCTCAGCTGGGAGAGC"],
    "tRNA T-arm": ["CAGGTTCGAATCCTG", "CGGGTTCGAATCCCG", "CGGGTTCGAGTCCCG", "CAGGTTCGATTCCTG",
                   "TGGGTTCGAATCCCA", "TCGGGTTCGAGTCCCGA"],
}
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def motif_hits(word):
    hits = []
    for name, variants in MOTIFS.items():
        for w in (word, rc(word)):
            if any((len(v) <= K and v in w) or (len(v) > K and w in v) for v in variants):
                hits.append(name)
                break
    return "; ".join(hits)


LUT = np.full(256, 255, dtype=np.uint8)
for i, ch in enumerate(b"ACGT"):
    LUT[ch] = i


def count_kmers(seqs):
    codes = LUT[np.frombuffer("".join(seqs).encode(), dtype=np.uint8)].reshape(len(seqs), -1)
    n, L = codes.shape
    m = L - K + 1
    total = np.zeros(4 ** K, dtype=np.int64)
    for s in range(0, n, 5000):
        c = codes[s:s + 5000].astype(np.int64)
        idx = np.zeros((c.shape[0], m), dtype=np.int64)
        for j in range(K):
            idx += c[:, j:j + m] * 4 ** (K - 1 - j)
        total += np.bincount(idx.ravel(), minlength=4 ** K)
    return total


def idx_to_word(i):
    return "".join("ACGT"[(i // 4 ** (K - 1 - j)) % 4] for j in range(K))


words = [idx_to_word(i) for i in range(4 ** K)]
word_index = {w: i for i, w in enumerate(words)}

summary_rows, report = [], ["# Experiment 3 — Step 06: words enriched beyond 4-mer statistics", "",
                            f"Window length {args.length} bp; real vs {args.shuffle} shuffle; "
                            f"8-mers merged with their reverse complement; min real count {args.min_count}.", ""]

for region in args.regions:
    path = os.path.join(args.data_root, region, f"windows_L{args.length}.tsv.gz")
    if not os.path.exists(path):
        print(f"Skipping {region}: {path} not found.")
        continue
    df = pd.read_csv(path, sep="\t", usecols=["kind", "seq"])
    real = count_kmers(df.loc[df.kind == "real", "seq"].tolist())
    shuf = count_kmers(df.loc[df.kind == args.shuffle, "seq"].tolist())

    rows, seen = [], set()
    for w in words:
        if w in seen:
            continue
        r = rc(w)
        seen.update([w, r])
        a, b = word_index[w], word_index[r]
        obs = real[a] + (real[b] if r != w else 0)
        exp = shuf[a] + (shuf[b] if r != w else 0)
        rows.append({"word": min(w, r), "reverse_complement": max(w, r), "palindrome": w == r,
                     "real_count": int(obs), "shuffled_count": int(exp)})
    tab = pd.DataFrame(rows)
    tab["log2_enrichment"] = np.log2((tab.real_count + 1) / (tab.shuffled_count + 1))
    tab = tab[tab.real_count >= args.min_count].sort_values("log2_enrichment", ascending=False)
    tab["motif"] = ""
    top = tab.head(args.top).copy()
    top["motif"] = top["word"].map(motif_hits)
    tab.loc[top.index, "motif"] = top["motif"]
    tab.to_csv(os.path.join(args.out_dir, f"enrichment_{region}.csv"), index=False)
    top.to_csv(os.path.join(args.out_dir, f"top_{region}.csv"), index=False)

    fam = {name: int(top["motif"].str.contains(name, regex=False).sum()) for name in MOTIFS}
    fam["(no known motif)"] = int((top["motif"] == "").sum())
    summary_rows.append({"region": region, **fam})

    print(f"\n=== {region}: top {args.top} 8-mers enriched in real vs {args.shuffle}-shuffled "
          f"({len(tab)} words with real count >= {args.min_count}) ===")
    show = top[["word", "reverse_complement", "real_count", "shuffled_count", "log2_enrichment", "motif"]]
    print(show.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    report += [f"## {region}", "", "| word | reverse complement | real | shuffled | log2 enrichment | known motif |",
               "|---|---|---|---|---|---|"]
    report += [f"| {r.word} | {r.reverse_complement} | {r.real_count} | {r.shuffled_count} | "
               f"{r.log2_enrichment:.2f} | {r.motif} |" for r in top.itertuples()]
    report.append("")

summary = pd.DataFrame(summary_rows)
summary.to_csv(os.path.join(args.out_dir, "motif_summary.csv"), index=False)
with open(os.path.join(args.out_dir, "report.md"), "w") as fh:
    fh.write("\n".join(report + ["## Motif families among the top words", "",
                                 "\n".join(["| " + " | ".join(map(str, summary.columns)) + " |", "|" + "---|" * len(summary.columns)]
                                           + ["| " + " | ".join(map(str, r)) + " |" for r in summary.itertuples(index=False)]), ""]))

print(f"\n=== Motif families among the top {args.top} words ===")
print(summary.T.to_string(header=False))
print(f"\nOutputs written to {args.out_dir}/")
