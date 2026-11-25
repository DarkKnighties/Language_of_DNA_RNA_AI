#!/usr/bin/env python3
"""
Experiment 5, step 01d - build the avian genome manifest.

Filters Supplementary Data 1 to the Experiment 5 cohort, joins it to the
extracted Figshare assemblies, and writes a manifest in the same spirit
as Experiment 1's data/metadata/ecoli/genome_manifest.csv.

Cohort (defaults, see Step 02 gate result in claude/experiment_5_plan.md):
  - BioProject PRJNA592536 only      -> lab/platform/assembler constant
  - Isolation source "Broiler chicken" -> removes the host confounder
    (wildfowl + gull are all Asymptomatic, turkey all Infection)
  - Population in {Infection, Asymptomatic} -> drops the 25 environment

Assembly filenames are '<Identifier>_<Isolate_name>.fas', flat.

Usage:
    python scripts/experiment_5/01d_build_manifest.py
    python scripts/experiment_5/01d_build_manifest.py --host all
    python scripts/experiment_5/01d_build_manifest.py --country "United Kingdom"
    python scripts/experiment_5/01d_build_manifest.py --dry-run

fasta_path is written relative to the repository root, matching the
convention Experiment 1's window inventories rely on.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SUPP = Path("data/raw/avian/41467_2021_20988_MOESM4_ESM.xlsx")
GENOME_DIR = Path("data/genomes/avian/assemblies")
OUT = Path("data/metadata/avian/avian_manifest.csv")

SHEET = "APEC metadata"
HEADER_KEY = "identifier"
PROJECT = "PRJNA592536"
HOST_DEFAULT = "Broiler chicken"

LABELS = {"Infection": 1, "Asymptomatic": 0}

# metadata column -> manifest column
RENAME = {
    "Identifier": "identifier",
    "Isolate_name": "isolate_name",
    "Country of isolation": "country",
    "Year of isolation": "year",
    "Phylogenetic group": "phylogroup",
    "Sequence type": "st",
    "Clonal complex": "clonal_complex",
    "Isolation source": "host",
    "Additional infection/isolation information": "isolation_detail",
    "Population": "population",
    "BioProject": "bioproject",
    "Biosample": "biosample",
    "Accession": "accession",
}


def load_supp(path: Path) -> pd.DataFrame:
    """Read the supplementary sheet with the real header and clean text.

    Duplicated from 01b_crosstab_avian.py on purpose: the numeric script
    prefixes are not importable module names, and the loader is small.

    Two things here are not optional:
      - the header is not row 0 (title + blank row precede it)
      - cleaning must NOT be gated on `dtype == object`; pandas 3.x gives
        string columns a dedicated 'str' dtype, so that test is False and
        the strip silently never runs. Population really does contain
        'Infection ' with a trailing space.
    """
    raw = pd.read_excel(path, sheet_name=SHEET, header=None)

    hdr_idx = None
    for i in range(min(10, len(raw))):
        vals = raw.iloc[i].astype(str).str.strip().str.lower()
        if (vals == HEADER_KEY).any():
            hdr_idx = i
            break
    if hdr_idx is None:
        raise SystemExit(f"no header row containing '{HEADER_KEY}' in {path}")

    header = raw.iloc[hdr_idx].astype(str).str.strip()
    header = header.str.replace(r"(?<=[a-z])[ab]$", "", regex=True)
    df = raw.iloc[hdr_idx + 1:].copy()
    df.columns = header

    for c in df.columns:
        if pd.api.types.is_numeric_dtype(df[c]):
            continue
        df[c] = (
            df[c].astype(str)
            .str.replace(" ", " ", regex=False)
            .str.replace("​", "", regex=False)
            .str.replace(r"\s+", " ", regex=True)
            .str.strip()
            .replace({"nan": np.nan, "": np.nan, "None": np.nan})
        )
    return df


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--supp", type=Path, default=SUPP)
    ap.add_argument("--genome-dir", type=Path, default=GENOME_DIR)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--project", default=PROJECT,
                    help=f"BioProject to keep (default {PROJECT}); 'all' to skip")
    ap.add_argument("--host", default=HOST_DEFAULT,
                    help=f"isolation source to keep (default '{HOST_DEFAULT}'); "
                         f"'all' to skip")
    ap.add_argument("--country", default=None,
                    help="optional country filter, e.g. 'United Kingdom'")
    ap.add_argument("--dry-run", action="store_true",
                    help="report only, write nothing")
    args = ap.parse_args()

    if not args.supp.exists():
        print(f"supplementary file not found: {args.supp}")
        return 1

    df = load_supp(args.supp)
    print(f"loaded {len(df)} rows from {args.supp.name}")

    # Identifier must be numeric; this also drops the footnote rows,
    # which carry prose in that column.
    df["_ident"] = pd.to_numeric(df["Identifier"], errors="coerce")
    n_before = len(df)
    df = df[df["_ident"].notna()].copy()
    if len(df) < n_before:
        print(f"  dropped {n_before - len(df)} non-numeric Identifier rows "
              f"(footnotes)")

    # --- cohort filters, each reported -----------------------------------
    print("\n-- cohort ---------------------------------------------------")
    print(f"  start                          {len(df)}")

    df = df[df["Population"].isin(LABELS)].copy()
    print(f"  labelled (Infection/Asympt.)   {len(df)}")

    if args.project != "all":
        df = df[df["BioProject"] == args.project].copy()
        print(f"  BioProject == {args.project:<16} {len(df)}")

    if args.host != "all":
        df = df[df["Isolation source"] == args.host].copy()
        print(f"  host == {args.host:<22} {len(df)}")

    if args.country:
        df = df[df["country" if "country" in df.columns
                    else "Country of isolation"] == args.country].copy()
        print(f"  country == {args.country:<19} {len(df)}")

    if df.empty:
        print("\n  cohort is empty - loosen the filters")
        return 1

    counts = df["Population"].value_counts()
    n_inf = int(counts.get("Infection", 0))
    n_asy = int(counts.get("Asymptomatic", 0))
    print(f"\n  final: {len(df)} genomes  |  {n_inf} Infection / "
          f"{n_asy} Asymptomatic  ({100 * n_inf / len(df):.0f}%/"
          f"{100 * n_asy / len(df):.0f}%)")

    # --- build the manifest ----------------------------------------------
    man = df.rename(columns=RENAME)[list(RENAME.values())].copy()
    man["identifier"] = df["_ident"].astype(int).values
    man["label"] = man["population"].map(LABELS).astype(int)
    man["genome_id"] = [f"AVIAN_{i:03d}" for i in range(1, len(man) + 1)]

    # Columns the reused Experiment 1 scripts require. sample_id is the
    # genome-level key they join on; pathogenicity_label is validated
    # against --labels by 03_extract_kmer_features_avian.py (pass
    # --labels "Infection,Asymptomatic" --positive-label Infection).
    man["sample_id"] = man["genome_id"]
    man["pathogenicity_label"] = man["population"]

    # Join key: '<Identifier>_<Isolate_name>.fas'
    man["fasta_name"] = (man["identifier"].astype(str) + "_"
                         + man["isolate_name"].astype(str) + ".fas")
    man["fasta_path"] = man["fasta_name"].apply(
        lambda n: str(args.genome_dir / n))
    man["fasta_exists"] = man["fasta_path"].apply(lambda p: Path(p).exists())

    # --- match report ----------------------------------------------------
    print("\n-- assemblies -----------------------------------------------")
    if not args.genome_dir.exists():
        print(f"  {args.genome_dir} does not exist yet - run 01c first")
    on_disk = sorted(p.name for p in args.genome_dir.glob("*.fas")) \
        if args.genome_dir.exists() else []
    print(f"  .fas files on disk              {len(on_disk)}")

    n_hit = int(man["fasta_exists"].sum())
    print(f"  cohort genomes matched          {n_hit}/{len(man)} "
          f"({100 * n_hit / len(man):.1f}%)")

    missing = man.loc[~man["fasta_exists"]]
    if len(missing):
        print(f"\n  {len(missing)} cohort genomes have no assembly file:")
        for _, r in missing.head(15).iterrows():
            print(f"    {r['genome_id']}  {r['fasta_name']}")
        if len(missing) > 15:
            print(f"    ... {len(missing) - 15} more")
        print("  (the Figshare tars have gaps - e.g. identifiers 1470, 1473)")

    if on_disk and n_hit:
        extra = len(on_disk) - n_hit
        print(f"\n  {extra} assemblies on disk are outside the cohort "
              f"(other projects/hosts) - left in place, not referenced")

    matched = man.loc[man["fasta_exists"]].copy()
    if len(matched):
        mc = matched["Population"].value_counts() \
            if "Population" in matched.columns \
            else matched["population"].value_counts()
        print(f"\n  usable cohort: {len(matched)} genomes  |  "
              f"{int(mc.get('Infection', 0))} Infection / "
              f"{int(mc.get('Asymptomatic', 0))} Asymptomatic")

    # --- grouping-variable health ----------------------------------------
    print("\n-- grouping variables (on the usable cohort) ----------------")
    for col in ("phylogroup", "st", "clonal_complex", "year"):
        if col not in matched.columns or matched.empty:
            continue
        n_null = int(matched[col].isna().sum())
        n_lvl = int(matched[col].nunique(dropna=True))
        pct = 100 * n_null / len(matched)
        note = "  <-- too many nulls to group on" if pct > 25 else ""
        print(f"  {col:<16} {n_lvl:>3} levels, {n_null:>3} null "
              f"({pct:.0f}%){note}")

    cols = ["sample_id", "genome_id", "identifier", "isolate_name",
            "label", "population", "pathogenicity_label",
            "phylogroup", "st", "clonal_complex", "year", "country", "host",
            "isolation_detail", "bioproject", "biosample", "accession",
            "fasta_name", "fasta_path", "fasta_exists"]
    man = man[cols]

    if args.dry_run:
        print("\n  --dry-run: nothing written")
        return 0

    args.out.parent.mkdir(parents=True, exist_ok=True)
    man.to_csv(args.out, index=False)
    print(f"\nwrote {len(man)} rows to {args.out}")
    print(f"  ({int(man['fasta_exists'].sum())} with an assembly on disk)")

    # The k-mer extractor raises on a missing FASTA, so when Figshare
    # does not cover every cohort genome also write a subset holding
    # only the rows that are actually usable. Feed THAT to step 03.
    ready_path = args.out.with_name(args.out.stem + "_ready.csv")
    ready = man.loc[man["fasta_exists"]].copy()
    if len(ready) < len(man):
        ready.to_csv(ready_path, index=False)
        print(f"wrote {len(ready)} usable rows to {ready_path}")
        print(f"  ({len(man) - len(ready)} rows without an assembly "
              f"were excluded)")
        use = ready_path
    else:
        use = args.out
        print("  every cohort genome has an assembly")

    print("\nNext: k-mer features (step 03). 10 kb windows, "
          "N-containing windows dropped:")
    print(f"""
  for k in 3 4 6; do
    python scripts/experiment_5/03_extract_kmer_features_avian.py \\
        --k $k \\
        --window-size 10000 \\
        --manifest {use} \\
        --output-dir data/processed/experiment_5/uk \\
        --fasta-column fasta_path \\
        --labels "Infection,Asymptomatic" \\
        --positive-label Infection \\
        --max-ambiguous-bases 0
  done
""")
    return 0


if __name__ == "__main__":
    sys.exit(main())