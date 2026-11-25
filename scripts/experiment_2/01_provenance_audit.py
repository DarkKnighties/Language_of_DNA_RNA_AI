"""
Experiment 2 - Step 01: Provenance and technical audit
======================================================

Question
    Do HP and NHP genomes differ in data source, sequencing platform,
    assembly pipeline, assembly quality or lineage, in ways a k-mer
    model could exploit?

Inputs (all already in the repo; no genome FASTA files needed)
    data/metadata/ecoli/ecoli_100_manifest.csv
    data/metadata/ecoli/genbank_fallback.csv
    data/processed/experiment_1/{train,test}/window_inventory_by_genome.csv
    data/processed/experiment_1/{train,test}/window_inventory_by_contig.csv

Outputs (analysis/experiment_2/provenance/)
    genome_provenance_table.csv     one row per genome, all audited fields
    categorical_association.csv     per-field purity, Cramer's V, permutation p
    numeric_comparison.csv          per-field HP vs NHP medians, Mann-Whitney p
    contingency_<field>.csv         HP/NHP counts for every level of each field
    ambiguous_contigs.csv           contigs with >= 1% ambiguous bases
    provenance_report.md            human-readable summary

Run from the repository root:
    python scripts/experiment_2/01_provenance_audit.py

Notes
    * Cramer's V is inflated when a field has many sparse levels at n=100.
      Read the purity columns and the raw contingency tables first; they
      are the real evidence.
    * The permutation test shuffles labels (default 5000 times), so p-values
      are valid even with sparse tables.
"""

import os
import re

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, mannwhitneyu

# --------------------------------------------------
# Configuration
# --------------------------------------------------

MANIFEST = "data/metadata/ecoli/ecoli_100_manifest.csv"
FALLBACK = "data/metadata/ecoli/genbank_fallback.csv"
INVENTORY_DIR = "data/processed/experiment_1"
SPLITS = ["train", "test"]

OUTPUT_DIR = "analysis/experiment_2/provenance"

N_PERMUTATIONS = 5000
RANDOM_STATE = 42
AMBIGUOUS_CONTIG_THRESHOLD = 1.0  # percent

os.makedirs(OUTPUT_DIR, exist_ok=True)
rng = np.random.default_rng(RANDOM_STATE)


# --------------------------------------------------
# Normalisers for messy metadata strings
# --------------------------------------------------

def platform_technologies(raw):
    """Collapse a free-text platform string to its set of technologies."""
    if pd.isna(raw):
        return "unknown"
    s = str(raw).lower()
    techs = []
    if any(t in s for t in ["illumina", "miseq", "hiseq", "nextseq", "novaseq"]):
        techs.append("Illumina")
    if any(t in s for t in ["nanopore", "minion", "miniion", "gridion", "promethion", "ont"]):
        techs.append("ONT")
    if any(t in s for t in ["pacbio", "pacific bio", "sequel", "rsii"]):
        techs.append("PacBio")
    if not techs:
        techs.append("other")
    return "+".join(sorted(techs))


def assembler_name(raw):
    """'Unicycler v. 0.4.8' -> 'Unicycler'."""
    if pd.isna(raw):
        return "unknown"
    s = str(raw).strip()
    s = re.split(r"\s+v\.?\s*|\s+version\s+|;|,", s, maxsplit=1, flags=re.I)[0]
    return s.strip().lower() or "unknown"


def parse_depth(raw):
    """'34x' / '100.0x' -> float; anything unparseable -> NaN."""
    if pd.isna(raw):
        return np.nan
    m = re.search(r"(\d+(?:\.\d+)?)", str(raw))
    return float(m.group(1)) if m else np.nan


def parse_year(raw):
    """First four-digit year in the string ('2015-01/2016-07' -> 2015)."""
    if pd.isna(raw):
        return np.nan
    m = re.search(r"(1[89]\d{2}|20\d{2})", str(raw))
    return float(m.group(1)) if m else np.nan


def achtman_st(raw):
    """Pull the Achtman (scheme 1) ST from 'MLST.Escherichia_coli_1.641,...'."""
    if pd.isna(raw):
        return "unknown"
    m = re.search(r"Escherichia_coli_1\.(\d+)", str(raw))
    return f"ST{m.group(1)}" if m else "unknown"


# --------------------------------------------------
# Load and assemble the per-genome table
# --------------------------------------------------

manifest = pd.read_csv(MANIFEST)
manifest = manifest.rename(columns={"midsem_id": "sample_id",
                                    "pathogenicity_label": "label"})

fallback_ids = set(pd.read_csv(FALLBACK)["midsem_id"])

genome_inv, contig_inv = [], []
for split in SPLITS:
    g = pd.read_csv(os.path.join(INVENTORY_DIR, split, "window_inventory_by_genome.csv"))
    g["split"] = split
    genome_inv.append(g)
    c = pd.read_csv(os.path.join(INVENTORY_DIR, split, "window_inventory_by_contig.csv"))
    c["split"] = split
    contig_inv.append(c)
genome_inv = pd.concat(genome_inv, ignore_index=True)
contig_inv = pd.concat(contig_inv, ignore_index=True)

inv_cols = ["sample_id", "split", "contig_count", "total_length",
            "ambiguous_bases", "ambiguity_percent", "gc_percent", "complete_windows"]
df = manifest.merge(genome_inv[inv_cols], on="sample_id", how="left", validate="one_to_one")

missing = df["split"].isna().sum()
if missing:
    print(f"WARNING: {missing} manifest genomes have no window inventory row.")

df["fallback_genbank"] = df["sample_id"].isin(fallback_ids)
df["platform_tech"] = df["sequencing_platform"].map(platform_technologies)
df["platform_raw"] = df["sequencing_platform"].fillna("unknown").str.strip()
df["assembler"] = df["assembly_method"].map(assembler_name)
df["bioproject"] = df["bioproject_accession"].fillna("unknown")
df["seq_center"] = df["sequencing_centers"].fillna("unknown").str.strip()
df["mlst_st"] = df["mlst"].map(achtman_st)
df["country"] = df["isolation_country"].fillna("unknown").str.strip()
df["depth_x"] = df["sequencing_depth"].map(parse_depth)
df["collection_year"] = df["collection_date"].map(parse_year)
df["completion_year"] = df["completion_date"].map(parse_year)

# Contig-level N50 from the inventory (assembly quality proxy).
def n50(lengths):
    lengths = np.sort(np.asarray(lengths))[::-1]
    cum = np.cumsum(lengths)
    return int(lengths[np.searchsorted(cum, cum[-1] / 2)])

n50_by_sample = contig_inv.groupby("sample_id")["contig_length"].apply(n50).rename("n50")
max_contig_amb = contig_inv.groupby("sample_id")["ambiguity_percent"].max().rename("max_contig_ambiguity_percent")
df = df.merge(n50_by_sample, on="sample_id", how="left")
df = df.merge(max_contig_amb, on="sample_id", how="left")

keep = ["sample_id", "label", "split", "fallback_genbank", "genome_name",
        "bioproject", "seq_center", "platform_raw", "platform_tech", "assembler",
        "assembly_method", "mlst_st", "country", "collection_year", "completion_year",
        "depth_x", "contig_count", "chromosomes", "plasmids", "n50", "total_length",
        "gc_percent", "ambiguous_bases", "ambiguity_percent",
        "max_contig_ambiguity_percent", "complete_windows",
        "checkm_compl_final", "checkm_contam_final", "isolation_source_category"]
table = df[keep].sort_values(["label", "bioproject", "sample_id"])
table.to_csv(os.path.join(OUTPUT_DIR, "genome_provenance_table.csv"), index=False)


# --------------------------------------------------
# Categorical fields: purity + association
# --------------------------------------------------

CATEGORICAL = ["bioproject", "seq_center", "platform_raw", "platform_tech",
               "assembler", "mlst_st", "country", "isolation_source_category",
               "split", "fallback_genbank"]

y = (df["label"] == "HP").to_numpy()


def cramers_v(ct):
    if ct.shape[0] < 2 or ct.shape[1] < 2:
        return np.nan
    chi2 = chi2_contingency(ct, correction=False)[0]
    n = ct.to_numpy().sum()
    return float(np.sqrt(chi2 / (n * (min(ct.shape) - 1))))


def chi2_stat(codes, n_levels, labels):
    """Fast Pearson chi-square for an (n_levels x 2) table from integer codes."""
    hp = np.bincount(codes[labels], minlength=n_levels).astype(float)
    tot = np.bincount(codes, minlength=n_levels).astype(float)
    nhp = tot - hp
    n, n_hp = tot.sum(), hp.sum()
    if n_levels < 2 or n_hp == 0 or n_hp == n:
        return 0.0
    exp_hp = tot * n_hp / n
    exp_nhp = tot * (n - n_hp) / n
    ok = tot > 0
    return float((((hp - exp_hp) ** 2 / exp_hp)[ok]).sum()
                 + (((nhp - exp_nhp) ** 2 / exp_nhp)[ok]).sum())


assoc_rows = []
for field in CATEGORICAL:
    levels = df[field].astype(str)
    ct = pd.crosstab(levels, df["label"]).reindex(columns=["HP", "NHP"], fill_value=0)
    ct["total"] = ct.sum(axis=1)
    ct = ct.sort_values("total", ascending=False)
    ct.to_csv(os.path.join(OUTPUT_DIR, f"contingency_{field}.csv"))

    known = ct.drop(index="unknown", errors="ignore")
    mixed = known[(known["HP"] > 0) & (known["NHP"] > 0)]
    pure = known[(known["HP"] == 0) | (known["NHP"] == 0)]
    multi = known[known["total"] >= 2]
    pure_multi = multi[(multi["HP"] == 0) | (multi["NHP"] == 0)]

    codes, uniques = pd.factorize(levels)
    observed = chi2_stat(codes, len(uniques), y)
    perm = np.array([chi2_stat(codes, len(uniques), rng.permutation(y))
                     for _ in range(N_PERMUTATIONS)])
    p_perm = (np.sum(perm >= observed) + 1) / (N_PERMUTATIONS + 1)

    assoc_rows.append({
        "field": field,
        "n_levels": len(known),
        "n_unknown": int(ct.loc["unknown", "total"]) if "unknown" in ct.index else 0,
        "mixed_levels": len(mixed),
        "pure_levels": len(pure),
        "genomes_in_pure_levels": int(pure["total"].sum()),
        "levels_with_2plus_genomes": len(multi),
        "pure_levels_with_2plus_genomes": len(pure_multi),
        "genomes_in_pure_levels_2plus": int(pure_multi["total"].sum()),
        "cramers_v": cramers_v(ct[["HP", "NHP"]]),
        "permutation_p": p_perm,
    })

assoc = pd.DataFrame(assoc_rows)
assoc.to_csv(os.path.join(OUTPUT_DIR, "categorical_association.csv"), index=False)


# --------------------------------------------------
# Numeric fields: HP vs NHP
# --------------------------------------------------

NUMERIC = ["contig_count", "chromosomes", "plasmids", "n50", "total_length",
           "gc_percent", "ambiguous_bases", "ambiguity_percent",
           "max_contig_ambiguity_percent", "complete_windows", "depth_x",
           "collection_year", "completion_year",
           "checkm_compl_final", "checkm_contam_final"]

num_rows = []
for field in NUMERIC:
    x = pd.to_numeric(df[field], errors="coerce")
    hp, nhp = x[df["label"] == "HP"].dropna(), x[df["label"] == "NHP"].dropna()
    if len(hp) < 2 or len(nhp) < 2:
        continue
    try:
        p = mannwhitneyu(hp, nhp, alternative="two-sided").pvalue
    except ValueError:
        p = np.nan
    num_rows.append({
        "field": field,
        "n_hp": len(hp), "n_nhp": len(nhp),
        "hp_median": hp.median(), "nhp_median": nhp.median(),
        "hp_mean": hp.mean(), "nhp_mean": nhp.mean(),
        "mannwhitney_p": p,
    })

numeric = pd.DataFrame(num_rows)
numeric.to_csv(os.path.join(OUTPUT_DIR, "numeric_comparison.csv"), index=False)


# --------------------------------------------------
# Ambiguous contigs (where the excluded windows come from)
# --------------------------------------------------

amb = contig_inv[contig_inv["ambiguity_percent"] >= AMBIGUOUS_CONTIG_THRESHOLD].copy()
amb = amb.merge(df[["sample_id", "bioproject", "assembler", "platform_raw"]],
                on="sample_id", how="left")
amb = amb.sort_values("ambiguity_percent", ascending=False)
amb_cols = ["sample_id", "label", "split", "bioproject", "assembler", "platform_raw",
            "contig_id", "contig_length", "ambiguous_bases", "ambiguity_percent",
            "complete_windows"]
amb[amb_cols].to_csv(os.path.join(OUTPUT_DIR, "ambiguous_contigs.csv"), index=False)


# --------------------------------------------------
# Report
# --------------------------------------------------

def md_table(frame, floatfmt="{:.3g}"):
    cols = list(frame.columns)
    lines = ["| " + " | ".join(map(str, cols)) + " |",
             "|" + "---|" * len(cols)]
    for _, r in frame.iterrows():
        cells = [floatfmt.format(v) if isinstance(v, float) else str(v) for v in r]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def top_levels(field, n=8):
    ct = pd.read_csv(os.path.join(OUTPUT_DIR, f"contingency_{field}.csv"), index_col=0)
    return md_table(ct.head(n).reset_index().rename(columns={"index": field, field: field}))


lines = [
    "# Experiment 2 — Step 01: Provenance audit",
    "",
    f"Genomes: {len(df)} (HP {int(y.sum())}, NHP {int((~y).sum())}). "
    f"Permutations: {N_PERMUTATIONS}.",
    "",
    "## Categorical fields",
    "",
    "`genomes_in_pure_levels_2plus` counts genomes in levels with 2+ genomes that "
    "hold only one class. A high value means the field alone predicts the label.",
    "",
    md_table(assoc),
    "",
    "## Numeric fields (HP vs NHP)",
    "",
    md_table(numeric),
    "",
]
for f in ["bioproject", "platform_raw", "platform_tech", "assembler", "mlst_st"]:
    lines += [f"## Top levels: `{f}`", "", top_levels(f), ""]

lines += [
    f"## Contigs with >= {AMBIGUOUS_CONTIG_THRESHOLD}% ambiguous bases",
    "",
    md_table(amb[amb_cols].head(20)) if len(amb) else "None.",
    "",
    "## Fallback (GenBank) genomes",
    "",
    md_table(df[df["fallback_genbank"]][["sample_id", "label", "split"]]),
    "",
]

with open(os.path.join(OUTPUT_DIR, "provenance_report.md"), "w") as fh:
    fh.write("\n".join(lines))


# --------------------------------------------------
# Console summary
# --------------------------------------------------

pd.set_option("display.width", 160)
print("\n=== Categorical association ===")
print(assoc[["field", "n_levels", "mixed_levels", "genomes_in_pure_levels_2plus",
             "cramers_v", "permutation_p"]].to_string(index=False))
print("\n=== Numeric comparison ===")
print(numeric[["field", "hp_median", "nhp_median", "hp_mean", "nhp_mean",
               "mannwhitney_p"]].to_string(index=False))
print(f"\nAmbiguous contigs (>= {AMBIGUOUS_CONTIG_THRESHOLD}%): {len(amb)} "
      f"across {amb['sample_id'].nunique()} genomes "
      f"({amb.drop_duplicates('sample_id')['label'].value_counts().to_dict()})")
print(f"\nOutputs written to {OUTPUT_DIR}/")