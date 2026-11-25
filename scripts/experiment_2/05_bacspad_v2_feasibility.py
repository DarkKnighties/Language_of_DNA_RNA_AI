"""
Experiment 2 - Step 05: Feasibility of a de-confounded dataset v2 (metadata only)
=================================================================================

Why
    Steps 02-04 showed the 6-mer HP/NHP signal disappears when lab AND lineage
    are both held out. A better dataset needs HP and NHP genomes that share
    labs, lineages and sequencing platforms. Before curating anything, this
    script measures how much of that BacSpad can actually supply for E. coli.

What it measures (no genome files needed)
    1. Class counts after progressively stricter quality filters.
    2. Project structure: projects containing BOTH classes, NHP concentration,
       how many NHP survive per-project caps.
    3. Lineage overlap: Achtman STs containing both HP and NHP, and how many
       HP/NHP pairs could be matched within ST (optionally from different labs).
    4. Platform overlap: platforms with both classes.
    5. Which of the current 100 genomes would pass each filter.

Input
    data/raw/bacspad/Genomes_labeled.csv
    data/metadata/ecoli/ecoli_100_manifest.csv   (to mark current genomes)

Outputs (analysis/experiment_2/v2_feasibility/)
    ecoli_bacspad_table.csv       one row per E. coli genome, normalised fields + filter flags
    filter_tiers.csv              HP/NHP counts per quality tier
    projects_by_class.csv         per project HP/NHP counts
    mixed_projects.csv            projects with both classes
    project_cap_simulation.csv    genomes left per class under per-project caps
    st_overlap.csv                per ST HP/NHP counts (STs with both classes first)
    st_matching_summary.csv       matchable HP/NHP pairs within ST, by tier and constraint
    platform_by_class.csv
    v2_feasibility_report.md

Run from the repository root:
    python scripts/experiment_2/05_bacspad_v2_feasibility.py
"""

import os
import re

import numpy as np
import pandas as pd

# --------------------------------------------------
# Configuration
# --------------------------------------------------

BACSPAD = "data/raw/bacspad/Genomes_labeled.csv"
CURRENT = "data/metadata/ecoli/ecoli_100_manifest.csv"
OUTPUT_DIR = "analysis/experiment_2/v2_feasibility"

SPECIES = "Escherichia coli"
PROJECT_CAPS = [1, 2, 3, 5, 10]

os.makedirs(OUTPUT_DIR, exist_ok=True)


# --------------------------------------------------
# Normalisers (same rules as step 01)
# --------------------------------------------------

def platform_technologies(raw):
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
    return "+".join(sorted(techs)) if techs else "other"


def assembler_name(raw):
    if pd.isna(raw):
        return "unknown"
    s = re.split(r"\s+v\.?\s*|\s+version\s+|;|,", str(raw).strip(), maxsplit=1, flags=re.I)[0]
    return s.strip().lower() or "unknown"


def achtman_st(raw):
    if pd.isna(raw):
        return "unknown"
    m = re.search(r"Escherichia_coli_1\.(\d+)", str(raw))
    return f"ST{m.group(1)}" if m else "unknown"


def to_num(series):
    return pd.to_numeric(series, errors="coerce")


# --------------------------------------------------
# Load
# --------------------------------------------------

raw = pd.read_csv(BACSPAD, low_memory=False)
print(f"BacSpad rows: {len(raw)}")

df = raw[(raw["species"] == SPECIES) & raw["pathogenicity_label"].isin(["HP", "NHP"])].copy()
df = df.rename(columns={"pathogenicity_label": "label"})
print(f"{SPECIES} with HP/NHP label: {len(df)} "
      f"({df['label'].value_counts().to_dict()})")

current_ids = set(pd.read_csv(CURRENT)["genome_id"].astype(str))
df["genome_id"] = df["genome_id"].astype(str)
df["in_current_100"] = df["genome_id"].isin(current_ids)

df["project"] = df["bioproject_accession"].fillna("unknown")
df["platform_raw"] = df["sequencing_platform"].fillna("unknown").astype(str).str.strip()
df["platform_tech"] = df["sequencing_platform"].map(platform_technologies)
df["assembler"] = df["assembly_method"].map(assembler_name)
df["mlst_st"] = df["mlst"].map(achtman_st)
df["contigs_n"] = to_num(df["contigs"])
df["chromosomes_n"] = to_num(df["chromosomes"])
df["checkm_compl"] = to_num(df["checkm_compl_final"])
df["checkm_contam"] = to_num(df["checkm_contam_final"])
df["has_assembly"] = df["assembly_accession"].notna()


# --------------------------------------------------
# 1. Quality tiers (cumulative)
# --------------------------------------------------

TIERS = [
    ("T0_all", pd.Series(True, index=df.index)),
    ("T1_has_assembly_accession", df["has_assembly"]),
    ("T2_checkm_compl>=99_contam<=2", (df["checkm_compl"] >= 99) & (df["checkm_contam"] <= 2)),
    ("T3_single_chromosome", df["chromosomes_n"] == 1),
    ("T4_contigs<=10", df["contigs_n"] <= 10),
]

mask = pd.Series(True, index=df.index)
tier_rows = []
for name, cond in TIERS:
    mask &= cond.fillna(False)
    df[name] = mask
    sub = df[mask]
    tier_rows.append({
        "tier": name,
        "HP": int((sub["label"] == "HP").sum()),
        "NHP": int((sub["label"] == "NHP").sum()),
        "projects_HP": sub[sub.label == "HP"]["project"].nunique(),
        "projects_NHP": sub[sub.label == "NHP"]["project"].nunique(),
        "current_100_passing": int(sub["in_current_100"].sum()),
    })
tiers = pd.DataFrame(tier_rows)
tiers.to_csv(os.path.join(OUTPUT_DIR, "filter_tiers.csv"), index=False)

df.drop(columns=[c for c in df.columns if c not in [
    "genome_id", "genome_name", "label", "in_current_100", "project", "platform_raw",
    "platform_tech", "assembler", "mlst_st", "contigs_n", "chromosomes_n",
    "checkm_compl", "checkm_contam", "assembly_accession", "isolation_source",
    "collection_date", "isolation_country"] + [t for t, _ in TIERS]]).to_csv(
    os.path.join(OUTPUT_DIR, "ecoli_bacspad_table.csv"), index=False)


# --------------------------------------------------
# 2. Projects
# --------------------------------------------------

def project_stats(sub):
    pc = pd.crosstab(sub["project"], sub["label"]).reindex(columns=["HP", "NHP"], fill_value=0)
    pc["total"] = pc.sum(axis=1)
    return pc.sort_values(["NHP", "HP"], ascending=False)


STRICT = "T2_checkm_compl>=99_contam<=2"   # main working tier

pc_all = project_stats(df)
pc_all.to_csv(os.path.join(OUTPUT_DIR, "projects_by_class.csv"))
mixed = pc_all[(pc_all["HP"] > 0) & (pc_all["NHP"] > 0)]
mixed.to_csv(os.path.join(OUTPUT_DIR, "mixed_projects.csv"))

cap_rows = []
for tier in ["T0_all", STRICT]:
    sub = df[df[tier] & (df["project"] != "unknown")]
    for cap in PROJECT_CAPS:
        capped = sub.groupby(["project", "label"]).head(cap)
        cap_rows.append({
            "tier": tier, "cap_per_project_per_class": cap,
            "HP": int((capped.label == "HP").sum()),
            "NHP": int((capped.label == "NHP").sum()),
            "projects_contributing_NHP": capped[capped.label == "NHP"]["project"].nunique(),
        })
caps = pd.DataFrame(cap_rows)
caps.to_csv(os.path.join(OUTPUT_DIR, "project_cap_simulation.csv"), index=False)

nhp_proj = pc_all[pc_all["NHP"] > 0]["NHP"]
top2_share = nhp_proj.head(2).sum() / nhp_proj.sum() if len(nhp_proj) else np.nan


# --------------------------------------------------
# 3. Lineage (ST) overlap and matching
# --------------------------------------------------

def st_table(sub):
    t = pd.crosstab(sub["mlst_st"], sub["label"]).reindex(columns=["HP", "NHP"], fill_value=0)
    t["both"] = (t["HP"] > 0) & (t["NHP"] > 0)
    return t.drop(index="unknown", errors="ignore").sort_values(
        ["both", "NHP", "HP"], ascending=False)


def matchable_pairs(sub, different_projects):
    """Greedy count of HP/NHP pairs within the same ST.
    different_projects=True: a pair's HP and NHP must come from different
    BioProjects (always true today, since no project mixes classes much,
    but kept explicit), and each project contributes at most one genome per ST."""
    total = 0
    for st, grp in sub[sub["mlst_st"] != "unknown"].groupby("mlst_st"):
        hp = grp[grp.label == "HP"]
        nhp = grp[grp.label == "NHP"]
        if different_projects:
            hp = hp.drop_duplicates("project")
            nhp = nhp.drop_duplicates("project")
        total += min(len(hp), len(nhp))
    return total


st_all = st_table(df)
st_all.to_csv(os.path.join(OUTPUT_DIR, "st_overlap.csv"))

match_rows = []
for tier in ["T0_all", STRICT, "T4_contigs<=10"]:
    sub = df[df[tier]]
    st = st_table(sub)
    match_rows.append({
        "tier": tier,
        "STs_with_both_classes": int(st["both"].sum()),
        "NHP_in_shared_STs": int(st.loc[st["both"], "NHP"].sum()),
        "HP_in_shared_STs": int(st.loc[st["both"], "HP"].sum()),
        "NHP_with_unknown_ST": int(((sub.label == "NHP") & (sub.mlst_st == "unknown")).sum()),
        "pairs_within_ST": matchable_pairs(sub, False),
        "pairs_within_ST_one_per_project": matchable_pairs(sub, True),
    })
matching = pd.DataFrame(match_rows)
matching.to_csv(os.path.join(OUTPUT_DIR, "st_matching_summary.csv"), index=False)


# --------------------------------------------------
# 4. Platforms
# --------------------------------------------------

plat = pd.crosstab(df["platform_raw"], df["label"]).reindex(columns=["HP", "NHP"], fill_value=0)
plat["total"] = plat.sum(axis=1)
plat = plat.sort_values("total", ascending=False)
plat.to_csv(os.path.join(OUTPUT_DIR, "platform_by_class.csv"))
plat_tech = pd.crosstab(df["platform_tech"], df["label"]).reindex(columns=["HP", "NHP"], fill_value=0)


# --------------------------------------------------
# Report
# --------------------------------------------------

def md(frame, index=False):
    f = frame.reset_index() if index else frame
    cols = [str(c) for c in f.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in f.iterrows():
        out.append("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r) + " |")
    return "\n".join(out)


report = [
    "# Experiment 2 — Step 05: Dataset v2 feasibility (BacSpad, E. coli)", "",
    f"E. coli genomes with HP/NHP label: {len(df)} "
    f"(HP {int((df.label == 'HP').sum())}, NHP {int((df.label == 'NHP').sum())}).", "",
    "## Quality tiers (cumulative)", "", md(tiers), "",
    "## Projects", "",
    f"- Projects with NHP: {len(nhp_proj)}. Top 2 hold {top2_share:.0%} of all NHP.",
    f"- Projects containing BOTH classes: {len(mixed)} "
    f"({int(mixed['total'].sum()) if len(mixed) else 0} genomes).", "",
    md(mixed.head(20), index=True) if len(mixed) else "_None._", "",
    "### Per-project caps", "", md(caps), "",
    "## Lineage overlap (Achtman ST)", "", md(matching), "",
    "Top STs containing both classes:", "",
    md(st_all[st_all["both"]].head(20).drop(columns="both"), index=True), "",
    "## Platforms", "", md(plat_tech, index=True), "",
    md(plat.head(15), index=True), "",
]
with open(os.path.join(OUTPUT_DIR, "v2_feasibility_report.md"), "w") as fh:
    fh.write("\n".join(report))

pd.set_option("display.width", 160)
print("\n=== Quality tiers (cumulative) ===")
print(tiers.to_string(index=False))
print(f"\n=== Projects ===\nProjects with NHP: {len(nhp_proj)} | top-2 share of NHP: {top2_share:.0%}"
      f" | projects with both classes: {len(mixed)}")
if len(mixed):
    print(mixed.head(15).to_string())
print("\n=== Per-project caps ===")
print(caps.to_string(index=False))
print("\n=== ST overlap / matching ===")
print(matching.to_string(index=False))
print("\nTop shared STs:")
print(st_all[st_all["both"]].head(15).drop(columns="both").to_string())
print("\n=== Platform technology by class ===")
print(plat_tech.to_string())
print(f"\nOutputs written to {OUTPUT_DIR}/")
