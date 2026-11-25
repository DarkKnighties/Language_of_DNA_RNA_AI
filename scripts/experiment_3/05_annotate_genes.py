"""
Experiment 3 - Step 05: Gene maps (coding vs intergenic regions)
================================================================

Why
    Step 04 inferred that the order real DNA carries beyond 5-mer counts is
    mostly the codon reading frame of genes. To test that directly, windows
    are split into "inside a gene" and "between genes" and the shuffle ladder
    is rerun on each (step 01 with --region, then steps 02-04).

What it does
    Predicts protein-coding genes in every genome with Prodigal (via pyrodigal,
    same algorithm, pip-installable), trained separately on each genome
    (single-genome mode, translation table 11). From the predicted genes it
    writes two kinds of region per contig:
        coding      : each predicted gene (complete genes only; partial genes at
                      contig edges are skipped)
        intergenic  : gaps between consecutive genes on the same contig
                      (stretches before the first / after the last gene of a
                      contig are skipped: they may hide genes cut by the contig
                      edge)
    Note: Prodigal predicts protein-coding genes only, so tRNA/rRNA genes count
    as intergenic here.

Inputs
    data/processed/experiment_1/{train,test}/window_inventory_by_genome.csv  (fasta_path)

Outputs
    data/processed/experiment_3/genes/regions.csv.gz
        sample_id, contig_id, start (0-based), end (exclusive), kind, strand
    analysis/experiment_3/genes/gene_summary.csv
        per genome: genes, coding fraction, intergenic regions >= 100 / 200 bp

Run from the repository root:
    pip install pyrodigal
    python scripts/experiment_3/05_annotate_genes.py
    python scripts/experiment_3/05_annotate_genes.py --workers 8
"""

import argparse
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd

try:
    import pyrodigal
except ImportError:
    sys.exit("pyrodigal not installed: pip install pyrodigal")

INVENTORY_DIR = "data/processed/experiment_1"
SPLITS = ["train", "test"]
OUT_REGIONS = "data/processed/experiment_3/genes/regions.csv.gz"
OUT_SUMMARY = "analysis/experiment_3/genes/gene_summary.csv"

parser = argparse.ArgumentParser()
parser.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
args = parser.parse_args()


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


def annotate(sample_id, path):
    contigs = list(read_fasta(path))
    finder = pyrodigal.GeneFinder(meta=False)
    finder.train(*[s.encode() for _, s in contigs if len(s) >= 1000], translation_table=11)
    rows, n_genes, coding_bp, total_bp = [], 0, 0, 0
    for cid, seq in contigs:
        total_bp += len(seq)
        genes = [g for g in finder.find_genes(seq.encode())
                 if not g.partial_begin and not g.partial_end]
        genes.sort(key=lambda g: g.begin)
        covered = []
        for g in genes:
            start, end = g.begin - 1, g.end            # pyrodigal: 1-based inclusive
            rows.append((sample_id, cid, start, end, "coding", "+" if g.strand == 1 else "-"))
            covered.append((start, end))
        n_genes += len(genes)
        # merge overlapping genes, then take the gaps between them
        merged = []
        for s, e in covered:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        coding_bp += sum(e - s for s, e in merged)
        for (s1, e1), (s2, e2) in zip(merged[:-1], merged[1:]):
            if s2 > e1:
                rows.append((sample_id, cid, e1, s2, "intergenic", "."))
    ig = [r for r in rows if r[4] == "intergenic"]
    summary = {"sample_id": sample_id, "contigs": len(contigs), "genome_bp": total_bp,
               "genes": n_genes, "coding_fraction": coding_bp / total_bp if total_bp else 0,
               "intergenic_regions": len(ig),
               "intergenic_ge100": sum(1 for r in ig if r[3] - r[2] >= 100),
               "intergenic_ge200": sum(1 for r in ig if r[3] - r[2] >= 200),
               "intergenic_bp": sum(r[3] - r[2] for r in ig)}
    return rows, summary


inv = pd.concat(
    [pd.read_csv(os.path.join(INVENTORY_DIR, s, "window_inventory_by_genome.csv")).assign(split=s)
     for s in SPLITS], ignore_index=True)[["sample_id", "label", "split", "fasta_path"]]
missing = [p for p in inv["fasta_path"] if not os.path.exists(p)]
if missing:
    sys.exit(f"ERROR: {len(missing)} FASTA files missing, e.g. {missing[:2]}")

os.makedirs(os.path.dirname(OUT_REGIONS), exist_ok=True)
os.makedirs(os.path.dirname(OUT_SUMMARY), exist_ok=True)
print(f"Annotating {len(inv)} genomes with pyrodigal {pyrodigal.__version__}, "
      f"{args.workers} workers", flush=True)

all_rows, summaries, t0 = [], [], time.time()
with ProcessPoolExecutor(max_workers=args.workers) as pool:
    futs = {pool.submit(annotate, r.sample_id, r.fasta_path): r.sample_id for r in inv.itertuples()}
    for n, fut in enumerate(as_completed(futs), 1):
        rows, s = fut.result()
        all_rows.extend(rows)
        summaries.append(s)
        print(f"  [{n:3d}/{len(inv)}] {s['sample_id']}: {s['genes']} genes, "
              f"coding {s['coding_fraction']:.1%}, intergenic >=100 bp: {s['intergenic_ge100']}",
              flush=True)

regions = pd.DataFrame(all_rows, columns=["sample_id", "contig_id", "start", "end", "kind", "strand"])
regions.sort_values(["sample_id", "contig_id", "start"]).to_csv(OUT_REGIONS, index=False)
summary = inv[["sample_id", "label", "split"]].merge(pd.DataFrame(summaries), on="sample_id")
summary.to_csv(OUT_SUMMARY, index=False)

lengths = regions.assign(length=regions["end"] - regions["start"])
print(f"\nDone in {(time.time() - t0) / 60:.1f} min.")
print("\n=== Per-genome summary (median [min-max]) ===")
for col in ["genes", "coding_fraction", "intergenic_ge100", "intergenic_ge200"]:
    s = summary[col]
    fmt = (lambda v: f"{v:.1%}") if col == "coding_fraction" else (lambda v: f"{v:.0f}")
    print(f"  {col:18s} {fmt(s.median())} [{fmt(s.min())}-{fmt(s.max())}]")
print("\n=== Region lengths (bp) ===")
print(lengths.groupby("kind")["length"].describe(percentiles=[0.25, 0.5, 0.75]).round(0).to_string())
for L in [100, 200, 500]:
    c = (lengths[lengths.kind == "intergenic"]["length"] >= L).groupby(lengths["sample_id"]).sum()
    print(f"  intergenic regions >= {L} bp per genome: median {c.median():.0f}, min {c.min():.0f}")
print(f"\nOutputs: {OUT_REGIONS}, {OUT_SUMMARY}")
