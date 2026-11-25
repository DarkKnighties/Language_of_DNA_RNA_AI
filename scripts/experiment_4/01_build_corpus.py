"""
Experiment 4 - Step 01: build the text corpus for the language analyses
=======================================================================

Purpose
    Experiments 1-3 used k-mer counts and a CNN. The brief also asks for word
    statistics, TF-IDF, word2vec, sequence embeddings and visualisation. This
    step turns every genome into the "text" those analyses need, once.

What it writes (data/processed/experiment_4/)   <- large, keep out of git
    windows_L{L}.tsv.gz      random A/C/G/T-only windows ("documents"), real DNA only
                             columns: sample_id, label, split, window_id, contig_id, start, length, seq
    genome_kmer_counts.npz   whole-genome strand-specific k-mer counts, k = 1..8
                             (arrays counts_k1 .. counts_k8, shape genomes x 4^k; sample_ids; acgt_bases)
    genes.tsv.gz             a random sample of complete predicted protein-coding genes per genome,
                             written 5'->3' in reading frame (start codon first): the "codon text"
                             columns: sample_id, label, split, gene_id, contig_id, begin, end, strand, seq
    genes_summary.csv        genes predicted, coding fraction, per genome
    build_log.csv

Gene prediction
    pyrodigal (Prodigal), single-genome mode, translation table 11 - the same
    tool and settings as the Experiment 3 coding/intergenic extension.

Splits
    Experiment 1's 80/20 genome split is carried in the `split` column. Later
    steps fit everything (TF-IDF weights, word2vec, models) on training genomes only.

Run from the repository root:
    python scripts/experiment_4/01_build_corpus.py
    python scripts/experiment_4/01_build_corpus.py --lengths 1000 --per-genome 400 --workers 4
    python scripts/experiment_4/01_build_corpus.py --no-genes          # skip gene prediction
Runtime: ~15-30 min for 100 genomes with 4 workers (gene prediction dominates).
"""

import argparse
import gzip
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lang_common import (CORPUS_DIR, RANDOM_STATE, count_kmers_1d, encode_one,  # noqa: E402
                         load_genome_table, read_fasta, sample_windows)

parser = argparse.ArgumentParser()
parser.add_argument("--lengths", type=int, nargs="+", default=[1000])
parser.add_argument("--per-genome", type=int, nargs="+", default=[400])
parser.add_argument("--max-k", type=int, default=8)
parser.add_argument("--genes-per-genome", type=int, default=1000)
parser.add_argument("--no-genes", action="store_true")
parser.add_argument("--workers", type=int, default=4)
parser.add_argument("--out-dir", default=CORPUS_DIR)
args = parser.parse_args()

if len(args.lengths) != len(args.per_genome):
    sys.exit("--lengths and --per-genome must have the same number of values.")


def process(job):
    gi, row = job
    rng = np.random.default_rng(RANDOM_STATE + gi)            # per-genome seed: same output for any --workers
    contigs = list(read_fasta(row["fasta_path"]))
    out = {"sample_id": row["sample_id"], "windows": {}, "counts": {}, "genes": [], "summary": {}}

    acgt = 0
    for k in range(1, args.max_k + 1):
        tot = np.zeros(4 ** k, dtype=np.int64)
        for _, s in contigs:
            tot += count_kmers_1d(encode_one(s), k)
        out["counts"][k] = tot
    acgt = int(out["counts"][1].sum())
    out["acgt"] = acgt

    for L, n in zip(args.lengths, args.per_genome):
        out["windows"][L] = sample_windows(contigs, L, n, rng)

    if not args.no_genes:
        import pyrodigal
        seqs = [s for _, s in contigs]
        finder = pyrodigal.GeneFinder(meta=False)
        finder.train(*[s.encode() for s in seqs])
        complete, coding_bp, n_genes = [], 0, 0
        for cid, s in contigs:
            for gidx, gene in enumerate(finder.find_genes(s.encode())):
                n_genes += 1
                coding_bp += gene.end - gene.begin + 1
                if gene.partial_begin or gene.partial_end:
                    continue
                gseq = gene.sequence()
                if len(gseq) % 3 or gseq.strip("ACGT"):
                    continue
                complete.append((f"{cid}_g{gidx}", cid, gene.begin, gene.end, gene.strand, gseq))
        pick = rng.permutation(len(complete))[:args.genes_per_genome]
        out["genes"] = [complete[i] for i in sorted(pick)]
        out["summary"] = {"sample_id": row["sample_id"], "genes_predicted": n_genes,
                          "complete_genes": len(complete), "genes_written": len(out["genes"]),
                          "coding_fraction": coding_bp / max(acgt, 1)}
    return out


if __name__ == "__main__":
    t0 = time.time()
    g = load_genome_table()
    missing = [p for p in g["fasta_path"] if not os.path.exists(p)]
    if missing:
        sys.exit(f"ERROR: {len(missing)} FASTA files missing, e.g. {missing[:2]}")
    os.makedirs(args.out_dir, exist_ok=True)
    print(f"Genomes: {len(g)} ({g['split'].value_counts().to_dict()}); windows {dict(zip(args.lengths, args.per_genome))}; "
          f"k = 1..{args.max_k}; genes: {'no' if args.no_genes else args.genes_per_genome}", flush=True)

    win_fh = {L: gzip.open(os.path.join(args.out_dir, f"windows_L{L}.tsv.gz"), "wt") for L in args.lengths}
    for fh in win_fh.values():
        fh.write("sample_id\tlabel\tsplit\twindow_id\tcontig_id\tstart\tlength\tseq\n")
    gene_fh = None
    if not args.no_genes:
        gene_fh = gzip.open(os.path.join(args.out_dir, "genes.tsv.gz"), "wt")
        gene_fh.write("sample_id\tlabel\tsplit\tgene_id\tcontig_id\tbegin\tend\tstrand\tseq\n")

    counts = {k: np.zeros((len(g), 4 ** k), dtype=np.int64) for k in range(1, args.max_k + 1)}
    acgt = np.zeros(len(g), dtype=np.int64)
    log, summ = [], []
    jobs = list(enumerate(g.to_dict("records")))
    meta = {r["sample_id"]: r for r in g.to_dict("records")}
    pos = {r["sample_id"]: i for i, r in enumerate(g.to_dict("records"))}

    with Pool(max(1, args.workers)) as pool:
        for n_done, res in enumerate(pool.imap(process, jobs), 1):
            sid = res["sample_id"]
            r, i = meta[sid], pos[sid]
            for k, v in res["counts"].items():
                counts[k][i] = v
            acgt[i] = res["acgt"]
            for L, wins in res["windows"].items():
                for wi, (cid, start, w) in enumerate(wins):
                    win_fh[L].write(f"{sid}\t{r['label']}\t{r['split']}\t{sid}_L{L}_{wi:04d}\t{cid}\t{start}\t{L}\t{w}\n")
                log.append({"sample_id": sid, "split": r["split"], "length": L,
                            "requested": args.per_genome[args.lengths.index(L)], "written": len(wins)})
            for gid, cid, b, e, strand, s in res["genes"]:
                gene_fh.write(f"{sid}\t{r['label']}\t{r['split']}\t{gid}\t{cid}\t{b}\t{e}\t{strand}\t{s}\n")
            if res["summary"]:
                summ.append(res["summary"])
            extra = f", genes {res['summary']['genes_written']}" if res["summary"] else ""
            print(f"  [{n_done:3d}/{len(g)}] {sid}: {res['acgt']:,} bp"
                  + "".join(f", L{L}={len(w)}" for L, w in res["windows"].items()) + extra, flush=True)

    for fh in win_fh.values():
        fh.close()
    if gene_fh:
        gene_fh.close()
    np.savez_compressed(os.path.join(args.out_dir, "genome_kmer_counts.npz"),
                        sample_ids=g["sample_id"].to_numpy(), acgt_bases=acgt,
                        **{f"counts_k{k}": v for k, v in counts.items()})
    pd.DataFrame(log).to_csv(os.path.join(args.out_dir, "build_log.csv"), index=False)
    if summ:
        s = pd.DataFrame(summ)
        s.to_csv(os.path.join(args.out_dir, "genes_summary.csv"), index=False)
        print(f"\nGenes per genome: median {s['genes_predicted'].median():.0f}; coding fraction median "
              f"{s['coding_fraction'].median():.3f}")
    print(f"Done in {(time.time() - t0) / 60:.1f} min. Outputs in {args.out_dir}/")
