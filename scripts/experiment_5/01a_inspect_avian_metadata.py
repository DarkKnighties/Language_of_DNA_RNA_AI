#!/usr/bin/env python3
"""
Inspect the Mageiros et al. 2021 avian E. coli supplementary metadata.

Experiment 5, step 01a. Read-only: prints structure so we can write the
manifest builder against the real schema.

Usage:
    python inspect_avian_metadata.py data/raw/avian/<file>.xlsx
    python inspect_avian_metadata.py data/raw/avian/<file>.csv

Needs: pandas, and openpyxl for .xlsx (pip install openpyxl).
"""

import sys
from pathlib import Path

import pandas as pd

# Column names we care about for Experiment 5, by keyword.
WANTED = {
    "label":      ["apec", "patho", "disease", "carriage", "commensal",
                   "status", "class", "group", "category"],
    "batch":      ["farm", "flock", "batch", "premis", "holding", "house",
                   "date", "year", "collect", "sampl"],
    "lineage":    ["st", "mlst", "sequence type", "clone", "phylogroup",
                   "serotype", "lineage"],
    "accession":  ["accession", "biosample", "bioproject", "sra", "ena",
                   "genbank", "assembly", "run", "prjna"],
    "source":     ["site", "organ", "tissue", "source", "host", "species",
                   "bird", "isolat"],
}

MAX_UNIQUE_TO_LIST = 25
PREVIEW_ROWS = 3


def classify(col: str) -> list[str]:
    """Which Experiment 5 roles this column name might fill."""
    low = col.strip().lower()
    hits = []
    for role, keys in WANTED.items():
        for k in keys:
            # Guard the short ones so 'st' doesn't match 'host' or 'distance'.
            if k in ("st", "ena"):
                if low == k or low.startswith(k + " ") or low.startswith(k + "_"):
                    hits.append(role)
                    break
            elif k in low:
                hits.append(role)
                break
    return hits


def report(df: pd.DataFrame, name: str) -> None:
    print(f"\n{'=' * 70}\nSHEET: {name}\n{'=' * 70}")
    print(f"shape: {df.shape[0]} rows x {df.shape[1]} cols\n")

    print("-- columns " + "-" * 58)
    for col in df.columns:
        n_uniq = df[col].nunique(dropna=True)
        n_null = df[col].isna().sum()
        roles = classify(str(col))
        tag = ("  <-- " + ",".join(sorted(set(roles)))) if roles else ""
        print(f"  {str(col)[:44]:<46} uniq={n_uniq:<6} null={n_null:<5}{tag}")

    print("\n-- value counts (low-cardinality columns) " + "-" * 27)
    for col in df.columns:
        n_uniq = df[col].nunique(dropna=True)
        if 0 < n_uniq <= MAX_UNIQUE_TO_LIST:
            print(f"\n  [{col}]")
            vc = df[col].value_counts(dropna=False)
            for val, cnt in vc.items():
                print(f"    {str(val)[:50]:<52} {cnt}")

    print(f"\n-- first {PREVIEW_ROWS} rows " + "-" * 50)
    with pd.option_context("display.max_columns", None,
                           "display.width", 200,
                           "display.max_colwidth", 28):
        print(df.head(PREVIEW_ROWS).to_string())


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__)
        return 2

    path = Path(sys.argv[1])
    if not path.exists():
        print(f"not found: {path}")
        return 1

    suffix = path.suffix.lower()

    if suffix in (".xlsx", ".xls", ".xlsm"):
        try:
            book = pd.ExcelFile(path)
        except ImportError:
            print("Reading .xlsx needs openpyxl:  pip install openpyxl")
            return 1
        print(f"file: {path.name}")
        print(f"sheets ({len(book.sheet_names)}): {book.sheet_names}")
        for sheet in book.sheet_names:
            # header=0 is a guess; supplementary tables often carry a title
            # row above the real header. If columns come back as
            # 'Unnamed: 0' etc., re-read that sheet with skiprows=1 or 2.
            report(book.parse(sheet), sheet)

    elif suffix in (".csv", ".tsv", ".txt"):
        sep = "\t" if suffix == ".tsv" else None
        df = pd.read_csv(path, sep=sep, engine="python")
        print(f"file: {path.name}")
        report(df, path.name)

    else:
        print(f"unhandled extension: {suffix}")
        print("If it's a zip or pdf, extract/convert first.")
        return 1

    print("\n" + "=" * 70)
    print("Report back: the column list, plus whether anything was tagged")
    print("'batch' (farm/flock/date) and 'lineage' (ST). Those two decide")
    print("the CV scheme and whether mlst needs installing.")
    print("=" * 70)
    return 0


if __name__ == "__main__":
    sys.exit(main())
