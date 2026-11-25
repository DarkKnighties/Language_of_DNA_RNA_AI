#!/usr/bin/env python3
"""
Experiment 5, step 02b - is the provenance difference lineage or technical?

02a found three metrics differing by label in the single-lab cohort:
contig_count (p=0.0195), gc_pct (p=0.0172), ambiguity_pct (p=0.0000).
That is the "step 04 finds the classes separable on assembly metadata"
branch, and what happens next depends entirely on WHY.

  - If the differences are driven by lineage composition (Infection is
    enriched for phylogroup G / ST117, Asymptomatic for A and B1, and
    lineages genuinely differ in GC and repeat content, which drives
    contig count in short-read assemblies), then this is lineage
    confounding. Grouped CV is designed to hold that out, and
    Experiment 5 proceeds as planned.

  - If the differences survive after conditioning on phylogroup, then
    something label-correlated is happening that the single-lab design
    was supposed to have removed. That changes what the experiment can
    claim and belongs in the report.

Approach: effect sizes, then the same tests within each phylogroup, then
on phylogroup-centred residuals (each genome minus its phylogroup's
median), which removes between-lineage differences and leaves only a
within-lineage label effect.

Usage:
    python scripts/experiment_5/02b_provenance_stratify.py
    python scripts/experiment_5/02b_provenance_stratify.py \
        --table analysis/experiment_5/contig_diagnostics_uk.csv

Read-only. Needs pandas, numpy, scipy.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

TABLE = Path("analysis/experiment_5/contig_diagnostics_uk.csv")
METRICS = ["contig_count", "n50", "total_length", "ambiguity_pct", "gc_pct"]
INF, ASY = "Infection", "Asymptomatic"
MIN_GROUP = 10          # smallest phylogroup worth testing on its own


def mw(a, b):
    """Mann-Whitney p plus Cliff's delta (effect size, -1..+1)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[~np.isnan(a)]
    b = b[~np.isnan(b)]
    if len(a) < 3 or len(b) < 3:
        return float("nan"), float("nan")
    try:
        u, p = mannwhitneyu(a, b, alternative="two-sided")
    except ValueError:
        return float("nan"), float("nan")
    delta = 2 * u / (len(a) * len(b)) - 1
    return p, delta


def star(p):
    if np.isnan(p):
        return "  n/a"
    if p < 0.001:
        return "  ***"
    if p < 0.01:
        return "   **"
    if p < 0.05:
        return "    *"
    return "     "


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", type=Path, default=TABLE)
    ap.add_argument("--min-group", type=int, default=MIN_GROUP)
    args = ap.parse_args()

    if not args.table.exists():
        print(f"table not found: {args.table}\nRun 02a with --out first.")
        return 1

    df = pd.read_csv(args.table)
    inf = df[df["population"] == INF]
    asy = df[df["population"] == ASY]
    print(f"{len(df)} genomes: {len(inf)} {INF}, {len(asy)} {ASY}")

    # ---- 1. ambiguity, characterised properly ---------------------------
    print("\n" + "=" * 72)
    print("1. AMBIGUITY - both medians were 0.00, so what drives p=0.0000?")
    print("=" * 72)
    print(f"  {'':<16} {'n>0':>6} {'% of class':>11} {'mean':>10} "
          f"{'median':>9} {'max':>10}")
    for name, sub in ((INF, inf), (ASY, asy)):
        amb = sub["ambiguity_pct"]
        n_pos = int((amb > 0).sum())
        print(f"  {name:<16} {n_pos:>6} {100 * n_pos / len(sub):>10.1f}% "
              f"{amb.mean():>10.5f} {amb.median():>9.5f} {amb.max():>10.5f}")
    tot_amb_i = inf["ambiguous_bases"].sum() if "ambiguous_bases" in df else 0
    tot_amb_a = asy["ambiguous_bases"].sum() if "ambiguous_bases" in df else 0
    print(f"\n  total ambiguous bases: {INF} {int(tot_amb_i):,}, "
          f"{ASY} {int(tot_amb_a):,}")
    print("  A tiny shift with many exact ties can be highly significant and")
    print("  still be biologically meaningless. Judge by the magnitudes above,")
    print("  not by p. Compare Experiment 2, where NHP averaged 2.64% N against")
    print("  HP's 0.19% - that was a real scaffolding artefact.")

    # ---- 2. effect sizes, unstratified ---------------------------------
    print("\n" + "=" * 72)
    print("2. EFFECT SIZES (unstratified)")
    print("=" * 72)
    print(f"  {'metric':<16} {'median Inf':>13} {'median Asy':>13} "
          f"{'Cliff d':>9} {'p':>9}")
    for m in METRICS:
        if m not in df.columns:
            continue
        p, d = mw(inf[m], asy[m])
        print(f"  {m:<16} {inf[m].median():>13,.3f} {asy[m].median():>13,.3f} "
              f"{d:>+9.3f} {p:>9.4f}{star(p)}")
    print("\n  Cliff's delta: 0.11 small, 0.28 medium, 0.43 large.")

    # ---- 3. within each phylogroup -------------------------------------
    print("\n" + "=" * 72)
    print("3. WITHIN EACH PHYLOGROUP - does the label effect survive?")
    print("=" * 72)
    if "phylogroup" not in df.columns:
        print("  no phylogroup column - skipped")
    else:
        for m in ("contig_count", "gc_pct"):
            if m not in df.columns:
                continue
            print(f"\n  [{m}]")
            print(f"    {'phylogroup':<12} {'n Inf':>6} {'n Asy':>6} "
                  f"{'med Inf':>12} {'med Asy':>12} {'Cliff d':>9} {'p':>9}")
            n_sig = n_test = 0
            for pg, sub in df.groupby("phylogroup"):
                a = sub[sub["population"] == INF][m]
                b = sub[sub["population"] == ASY][m]
                if len(a) < args.min_group or len(b) < args.min_group:
                    continue
                p, d = mw(a, b)
                n_test += 1
                if not np.isnan(p) and p < 0.05:
                    n_sig += 1
                print(f"    {str(pg):<12} {len(a):>6} {len(b):>6} "
                      f"{a.median():>12,.3f} {b.median():>12,.3f} "
                      f"{d:>+9.3f} {p:>9.4f}{star(p)}")
            if n_test:
                print(f"    -> {n_sig}/{n_test} phylogroups significant "
                      f"at p<0.05 (expect ~{0.05 * n_test:.1f} by chance)")
            else:
                print(f"    -> no phylogroup has >={args.min_group} of both "
                      f"classes; cannot stratify")

    # ---- 4. phylogroup-centred residuals -------------------------------
    print("\n" + "=" * 72)
    print("4. PHYLOGROUP-CENTRED RESIDUALS - the pooled test, lineage removed")
    print("=" * 72)
    if "phylogroup" not in df.columns:
        print("  no phylogroup column - skipped")
    else:
        print(f"  {'metric':<16} {'Cliff d raw':>12} {'Cliff d centred':>16} "
              f"{'p centred':>11}")
        for m in METRICS:
            if m not in df.columns:
                continue
            cen = df[m] - df.groupby("phylogroup")[m].transform("median")
            ci = cen[df["population"] == INF]
            ca = cen[df["population"] == ASY]
            p_raw, d_raw = mw(inf[m], asy[m])
            p_cen, d_cen = mw(ci, ca)
            print(f"  {m:<16} {d_raw:>+12.3f} {d_cen:>+16.3f} "
                  f"{p_cen:>11.4f}{star(p_cen)}")
        print("\n  If |Cliff d| shrinks towards 0 and p loses significance,")
        print("  the raw difference was lineage composition, not a")
        print("  label-linked technical artefact.")

    # ---- 5. same for ST117 / phylogroup G membership -------------------
    print("\n" + "=" * 72)
    print("5. THE APEC LINEAGES - are they driving it?")
    print("=" * 72)
    if "st" in df.columns:
        is117 = df["st"].astype(str).str.strip() == "117"
        print(f"  ST117 genomes: {int(is117.sum())} "
              f"({int((is117 & (df['population'] == INF)).sum())} Inf / "
              f"{int((is117 & (df['population'] == ASY)).sum())} Asy)")
        for m in ("contig_count", "gc_pct"):
            if m not in df.columns:
                continue
            p, d = mw(df.loc[is117, m], df.loc[~is117, m])
            print(f"    {m:<16} ST117 vs rest: median "
                  f"{df.loc[is117, m].median():,.3f} vs "
                  f"{df.loc[~is117, m].median():,.3f}  "
                  f"Cliff d {d:+.3f}, p {p:.4f}{star(p)}")
        print("  A strong ST117-vs-rest effect on the same metrics that")
        print("  differ by label is the signature of lineage driving both.")
    else:
        print("  no st column - skipped")

    print("\n" + "=" * 72)
    print("VERDICT TO WRITE DOWN")
    print("=" * 72)
    print("  Lineage explanation  -> sections 3/4 lose significance, effect")
    print("    sizes shrink. Proceed; grouped CV already holds lineage out,")
    print("    and report the raw differences with this stratification.")
    print("  Technical explanation -> differences survive centring. Report")
    print("    that the single-lab set is not fully homogeneous, and treat")
    print("    the headline AUC as an upper bound.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
