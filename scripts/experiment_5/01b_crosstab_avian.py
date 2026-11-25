#!/usr/bin/env python3
"""
Experiment 5, step 01b — is the single-lab avian subset usable?

Reads Supplementary Data 1 (Mageiros et al. 2021), restricts to the
genomes sequenced for that study (one lab / platform / assembler), and
cross-tabulates the pathogenicity label against every potential
confounder that survives the restriction.

The question it answers: with lab held constant by construction, how
badly is the label still confounded with lineage, year and isolation
source?

Usage:
    python 01b_crosstab_avian.py data/raw/avian/41467_2021_20988_MOESM4_ESM.xlsx
    python 01b_crosstab_avian.py <file.xlsx> --project PRJNA592536
    python 01b_crosstab_avian.py <file.xlsx> --out analysis/experiment_5/crosstabs

Read-only except for optional --out. Needs pandas, openpyxl, numpy.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SHEET = "APEC metadata"
HEADER_KEY = "identifier"   # header row = the one holding this cell
LABEL_COL = "Population"
PROJECT_COL = "BioProject"
INFECTION = "Infection"
ASYMPTOMATIC = "Asymptomatic"

# Confounders to test, in the order they matter for Experiment 5.
CONFOUNDERS = [
    ("Phylogenetic group", "phylogroup"),
    ("Clonal complex", "clonal complex"),
    ("Sequence type", "ST"),
    ("Year of isolation", "year"),
    ("Country of isolation", "country"),
    ("Isolation source", "host"),
]


def load(path: Path, sheet: str = SHEET) -> pd.DataFrame:
    """Read the sheet with the real header, drop title/footnote rows.

    The sheet opens with a title row and a blank row, so the real header
    is not row 0. Find it by looking for the 'Identifier' cell rather
    than hardcoding an offset.
    """
    raw = pd.read_excel(path, sheet_name=sheet, header=None)

    hdr_idx = None
    for i in range(min(10, len(raw))):
        vals = raw.iloc[i].astype(str).str.strip().str.lower()
        if (vals == HEADER_KEY).any():
            hdr_idx = i
            break
    if hdr_idx is None:
        raise SystemExit(
            f"no header row containing '{HEADER_KEY}' in the first 10 rows "
            f"of sheet '{sheet}' - check the file"
        )
    print(f"header row found at index {hdr_idx}")

    header = raw.iloc[hdr_idx].astype(str).str.strip()
    # Footnote markers are appended to some names ('Sequence typea').
    header = header.str.replace(r"(?<=[a-z])[ab]$", "", regex=True)
    df = raw.iloc[hdr_idx + 1:].copy()
    df.columns = header
    # Footnote rows at the bottom have no Identifier.
    df = df[df["Identifier"].notna()].reset_index(drop=True)

    # Clean every non-numeric column. NB: do not gate this on
    # `dtype == object` - pandas 3.x gives string columns a dedicated
    # 'str' dtype, so that test is False and the cleaning silently
    # never runs. The real file has trailing spaces in Population
    # ('Infection ') which then break every label comparison.
    for c in df.columns:
        if pd.api.types.is_numeric_dtype(df[c]):
            continue
        df[c] = (
            df[c].astype(str)
            .str.replace(" ", " ", regex=False)   # nbsp
            .str.replace("​", "", regex=False)    # zero-width space
            .str.replace(r"\s+", " ", regex=True)
            .str.strip()
            .replace({"nan": np.nan, "": np.nan, "None": np.nan})
        )
    return df


def crosstab(df: pd.DataFrame, col: str, pretty: str, top: int | None = None):
    """Label x confounder, with a mixed/pure breakdown."""
    if col not in df.columns:
        print(f"\n  [{pretty}] column '{col}' not found - skipped")
        return None

    ct = pd.crosstab(df[col], df[LABEL_COL], dropna=False)
    # Zero-filling a missing label silently discards its real counts, so
    # make it loud: a label absent here means the values did not match.
    for lab in (INFECTION, ASYMPTOMATIC):
        if lab not in ct.columns:
            print(f"\n  !! WARNING: label {lab!r} not found in column "
                  f"'{LABEL_COL}'. Values present: "
                  f"{sorted(repr(v) for v in df[LABEL_COL].dropna().unique())}")
            print("     Counts for it are being reported as zero - fix the "
                  "label normalisation before trusting this table.")
            ct[lab] = 0
    ct = ct[[INFECTION, ASYMPTOMATIC]]
    ct["total"] = ct.sum(axis=1)
    ct = ct.sort_values("total", ascending=False)

    shown = ct if top is None else ct.head(top)
    print(f"\n  [{pretty}]  ({ct.shape[0]} levels)")
    print(f"    {'level':<24} {INFECTION:>10} {ASYMPTOMATIC:>13} {'total':>7}  purity")
    for level, row in shown.iterrows():
        inf, asy, tot = int(row[INFECTION]), int(row[ASYMPTOMATIC]), int(row["total"])
        purity = max(inf, asy) / tot if tot else float("nan")
        flag = "  <-- pure" if (inf == 0) ^ (asy == 0) else ""
        print(f"    {str(level)[:22]:<24} {inf:>10} {asy:>13} {tot:>7}   {purity:.2f}{flag}")
    if top is not None and ct.shape[0] > top:
        print(f"    ... {ct.shape[0] - top} more levels")

    mixed = ((ct[INFECTION] > 0) & (ct[ASYMPTOMATIC] > 0)).sum()
    in_mixed = ct.loc[(ct[INFECTION] > 0) & (ct[ASYMPTOMATIC] > 0), "total"].sum()
    print(f"    mixed levels: {mixed}/{ct.shape[0]}  "
          f"| genomes in mixed levels: {in_mixed}/{int(ct['total'].sum())} "
          f"({100 * in_mixed / max(int(ct['total'].sum()), 1):.0f}%)")
    return ct


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("path", type=Path)
    ap.add_argument("--project", default="PRJNA592536",
                    help="BioProject to restrict to (the single-lab subset)")
    ap.add_argument("--sheet", default=SHEET)
    ap.add_argument("--out", type=Path, default=None,
                    help="optional dir to write the crosstabs as CSV")
    args = ap.parse_args()

    if not args.path.exists():
        print(f"not found: {args.path}")
        return 1

    df = load(args.path, args.sheet)
    print(f"loaded {len(df)} isolates, {df.shape[1]} columns")
    print(f"labels: {dict(df[LABEL_COL].value_counts(dropna=False))}")

    # --- full collection: label x project, the Experiment 2 test ---------
    print("\n" + "=" * 70)
    print("FULL COLLECTION - label x BioProject")
    print("=" * 70)
    crosstab(df, PROJECT_COL, "BioProject")

    # --- the single-lab subset ------------------------------------------
    sub = df[df[PROJECT_COL] == args.project].copy()
    sub = sub[sub[LABEL_COL].isin([INFECTION, ASYMPTOMATIC])]

    print("\n" + "=" * 70)
    print(f"SINGLE-LAB SUBSET - {args.project}")
    print("=" * 70)
    n_inf = int((sub[LABEL_COL] == INFECTION).sum())
    n_asy = int((sub[LABEL_COL] == ASYMPTOMATIC).sum())
    print(f"  {len(sub)} labelled genomes: {n_inf} {INFECTION}, {n_asy} {ASYMPTOMATIC}")
    if len(sub):
        print(f"  class balance: {100 * n_inf / len(sub):.0f}% / "
              f"{100 * n_asy / len(sub):.0f}%")

    if n_inf == 0 or n_asy == 0:
        print("\n  STOP: this project does not contain both classes.")
        print("  The single-lab design does not work with this dataset.")
        return 0

    tables = {}
    for col, pretty in CONFOUNDERS:
        top = 20 if pretty in ("ST", "clonal complex") else None
        ct = crosstab(sub, col, pretty, top=top)
        if ct is not None:
            tables[pretty] = ct

    # --- verdict --------------------------------------------------------
    print("\n" + "=" * 70)
    print("VERDICT")
    print("=" * 70)
    print(f"  Lab, platform and assembler: constant by construction ({args.project}).")
    print(f"  Usable genomes: {len(sub)} ({n_inf}/{n_asy}).")

    for key in ("phylogroup", "clonal complex", "ST"):
        if key not in tables:
            continue
        ct = tables[key]
        tot = int(ct["total"].sum())
        in_mixed = int(ct.loc[(ct[INFECTION] > 0) & (ct[ASYMPTOMATIC] > 0), "total"].sum())
        frac = in_mixed / max(tot, 1)
        if frac >= 0.70:
            note = "usable - grouped CV has signal to work with"
        elif frac >= 0.40:
            note = "marginal - grouped CV will lose a lot of data"
        else:
            note = "SEVERE - label is nearly determined by this"
        print(f"  {key:<16} {100 * frac:>3.0f}% of genomes in mixed levels   {note}")

    print("\n  Compare Experiment 2 (BacSPaD): 0% of genomes in mixed BioProjects,")
    print("  85/100 in mixed phylogroups.")

    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        for pretty, ct in tables.items():
            slug = pretty.replace(" ", "_")
            ct.to_csv(args.out / f"label_x_{slug}.csv")
        sub.to_csv(args.out / "single_lab_subset.csv", index=False)
        print(f"\n  wrote {len(tables) + 1} files to {args.out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())