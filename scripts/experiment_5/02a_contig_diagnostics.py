#!/usr/bin/env python3
"""
Experiment 5, step 02a - contig diagnostics and window-size choice.

Experiment 1 used 100 kb windows on closed E. coli chromosomes. The
avian assemblies are SPAdes draft contigs, and the window counter in
experiment_1/02_window_inventory.py takes complete windows PER CONTIG
(length // window_size), so every contig shorter than the window size
contributes nothing.

Two questions this answers before any window size is fixed:

  1. How much sequence survives at each candidate window size?
  2. Does that loss correlate with the label? If pathogenic genomes are
     better assembled (or worse), window coverage becomes a proxy for
     the label and we have rebuilt the Experiment 2 problem in a new
     form. This is the check that matters.

It also gives an early read on the step 04 provenance control: contig
count, N50 and assembly length by label should NOT differ, because
every genome came off the same platform and assembler.

Usage:
    python scripts/experiment_5/02a_contig_diagnostics.py
    python scripts/experiment_5/02a_contig_diagnostics.py \
        --manifest data/metadata/avian/avian_manifest.csv
    python scripts/experiment_5/02a_contig_diagnostics.py \
        --window-sizes 100000 50000 20000 10000 5000 1000

Read-only. Needs pandas, numpy, scipy.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

MANIFEST = Path("data/metadata/avian/avian_manifest_uk.csv")
WINDOW_SIZES = [100_000, 50_000, 20_000, 10_000, 5_000, 1_000]
VALID = set("ACGT")


def contig_stats(path: Path):
    """One pass per genome: per-contig lengths plus base composition."""
    lengths, n_amb, n_gc, n_acgt = [], 0, 0, 0
    with open(path, "r") as fh:
        parts = fh.read().split(">")
    for rec in parts:
        if not rec.strip():
            continue
        lines = rec.split("\n", 1)
        if len(lines) < 2:
            continue
        seq = lines[1].replace("\n", "").upper()
        if not seq:
            continue
        lengths.append(len(seq))
        a = seq.count("A") + seq.count("C") + seq.count("G") + seq.count("T")
        n_acgt += a
        n_amb += len(seq) - a
        n_gc += seq.count("G") + seq.count("C")
    return np.array(sorted(lengths, reverse=True)), n_acgt, n_amb, n_gc


def n50(sorted_desc: np.ndarray) -> int:
    if sorted_desc.size == 0:
        return 0
    half = sorted_desc.sum() / 2
    return int(sorted_desc[np.cumsum(sorted_desc) >= half][0])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path, default=MANIFEST)
    ap.add_argument("--window-sizes", type=int, nargs="+", default=WINDOW_SIZES)
    ap.add_argument("--out", type=Path, default=None,
                    help="optional CSV of the per-genome table")
    args = ap.parse_args()

    if not args.manifest.exists():
        print(f"manifest not found: {args.manifest}")
        return 1

    man = pd.read_csv(args.manifest)
    man = man[man["fasta_exists"]].reset_index(drop=True)
    if man.empty:
        print("no genomes with assemblies in this manifest")
        return 1
    print(f"{len(man)} genomes from {args.manifest.name}")
    print(f"labels: {dict(man['population'].value_counts())}\n")

    rows = []
    for i, r in man.iterrows():
        p = Path(r["fasta_path"])
        if not p.exists():
            continue
        lens, acgt, amb, gc = contig_stats(p)
        total = int(lens.sum())
        rec = {
            "genome_id": r["genome_id"],
            "population": r["population"],
            "label": r["label"],
            "st": r.get("st"),
            "phylogroup": r.get("phylogroup"),
            "contig_count": int(lens.size),
            "total_length": total,
            "longest_contig": int(lens[0]) if lens.size else 0,
            "n50": n50(lens),
            "ambiguous_bases": amb,
            "ambiguity_pct": 100 * amb / total if total else 0.0,
            "gc_pct": 100 * gc / acgt if acgt else 0.0,
        }
        for w in args.window_sizes:
            wins = int((lens // w).sum())
            rec[f"win_{w}"] = wins
            rec[f"cov_{w}"] = 100 * wins * w / total if total else 0.0
        rows.append(rec)
        if (i + 1) % 50 == 0:
            print(f"  ...{i + 1}/{len(man)}")

    df = pd.DataFrame(rows)
    print(f"\nread {len(df)} assemblies\n")

    # ---- assembly shape -------------------------------------------------
    print("=" * 72)
    print("ASSEMBLY SHAPE")
    print("=" * 72)
    for col in ("contig_count", "total_length", "n50", "longest_contig"):
        q = df[col].quantile([0, .25, .5, .75, 1]).astype(int)
        print(f"  {col:<16} min {q[0]:>9,}  q1 {q[.25]:>9,}  "
              f"med {q[.5]:>9,}  q3 {q[.75]:>9,}  max {q[1]:>9,}")

    # ---- window coverage by size ---------------------------------------
    print("\n" + "=" * 72)
    print("WINDOW COVERAGE BY WINDOW SIZE")
    print("=" * 72)
    print(f"  {'window':>8} {'windows/genome':>16} {'total windows':>14} "
          f"{'mean coverage':>14} {'genomes w/ 0':>13}")
    for w in args.window_sizes:
        wins, cov = df[f"win_{w}"], df[f"cov_{w}"]
        print(f"  {w:>8,} {wins.mean():>16.1f} {int(wins.sum()):>14,} "
              f"{cov.mean():>13.1f}% {int((wins == 0).sum()):>13}")

    # ---- the confound check --------------------------------------------
    print("\n" + "=" * 72)
    print("DOES WINDOW LOSS CORRELATE WITH THE LABEL?")
    print("=" * 72)
    inf = df[df["population"] == "Infection"]
    asy = df[df["population"] == "Asymptomatic"]
    if inf.empty or asy.empty:
        print("  only one class present - cannot test")
    else:
        print(f"  Infection n={len(inf)}, Asymptomatic n={len(asy)}")
        print(f"\n  {'window':>8} {'cov Inf':>10} {'cov Asy':>10} "
              f"{'diff':>8} {'Mann-Whitney p':>16}")
        for w in args.window_sizes:
            a, b = inf[f"cov_{w}"], asy[f"cov_{w}"]
            try:
                _, p = mannwhitneyu(a, b, alternative="two-sided")
            except ValueError:
                p = float("nan")
            flag = "  <-- CONFOUNDED" if p < 0.05 else ""
            print(f"  {w:>8,} {a.mean():>9.1f}% {b.mean():>9.1f}% "
                  f"{a.mean() - b.mean():>+7.1f}% {p:>16.4f}{flag}")

        # ---- early look at the step 04 provenance control --------------
        print("\n" + "=" * 72)
        print("PROVENANCE CONTROL (step 04 preview) - these SHOULD be null")
        print("=" * 72)
        print(f"  {'metric':<18} {'Infection':>14} {'Asymptomatic':>14} "
              f"{'Mann-Whitney p':>16}")
        for col in ("contig_count", "n50", "total_length",
                    "ambiguity_pct", "gc_pct"):
            a, b = inf[col], asy[col]
            try:
                _, p = mannwhitneyu(a, b, alternative="two-sided")
            except ValueError:
                p = float("nan")
            flag = "  <-- differs" if p < 0.05 else ""
            print(f"  {col:<18} {a.median():>14,.2f} {b.median():>14,.2f} "
                  f"{p:>16.4f}{flag}")
        print("\n  A significant difference here means the single-lab set is")
        print("  not as homogeneous as the methods imply - report it.")

    # ---- recommendation -------------------------------------------------
    print("\n" + "=" * 72)
    print("READING THIS")
    print("=" * 72)
    print("  Pick the largest window size that gives high coverage AND a")
    print("  non-significant label difference. Coverage near 100% means")
    print("  little sequence is discarded; a significant p means window")
    print("  loss itself carries label information, which is exactly the")
    print("  artefact Experiment 2 was about.")
    print("  Experiment 1 used 100,000 bp on closed chromosomes for")
    print("  comparison (~50 windows/genome, ~4,037 windows over 80).")

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(args.out, index=False)
        print(f"\n  per-genome table -> {args.out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
