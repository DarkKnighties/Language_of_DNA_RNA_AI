import pandas as pd
from pathlib import Path
import matplotlib.pyplot as plt


# ============================================================
# Paths
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]

DATA_PATH = (
    PROJECT_ROOT
    / "data"
    / "raw"
    / "bacspad"
    / "Genomes_labeled.csv"
)

ANALYSIS_DIR = PROJECT_ROOT / "analysis" / "dataset_audit"
TABLE_DIR = ANALYSIS_DIR / "tables"
FIGURE_DIR = ANALYSIS_DIR / "figures"
REPORT_DIR = ANALYSIS_DIR / "reports"

for directory in [TABLE_DIR, FIGURE_DIR, REPORT_DIR]:
    directory.mkdir(parents=True, exist_ok=True)


# ============================================================
# Load data
# ============================================================

df = pd.read_csv(DATA_PATH)


# ============================================================
# Normalize numeric metadata
# ============================================================
# BacSPaD metadata may contain numeric-looking values stored as
# strings (for example because of formatting or missing entries).
# Keep the raw CSV untouched, but create numeric analysis columns.

for column in ["gc_content", "genome_length", "checkm_compl_final", "checkm_contam_final"]:
    if column in df.columns:
        cleaned = (
            df[column]
            .astype("string")
            .str.strip()
            .str.replace(",", "", regex=False)
            .str.replace("%", "", regex=False)
        )
        df[f"{column}_numeric"] = pd.to_numeric(
            cleaned,
            errors="coerce",
        )


# ============================================================
# Helper functions
# ============================================================

def save_csv(dataframe, filename):
    dataframe.to_csv(TABLE_DIR / filename, index=True)


def save_figure(filename):
    plt.tight_layout()
    plt.savefig(FIGURE_DIR / filename, dpi=300, bbox_inches="tight")
    plt.close()


def format_value(value):
    if pd.isna(value):
        return "NA"
    if isinstance(value, float):
        return f"{value:.3f}"
    return str(value)


# ============================================================
# Basic dataset information
# ============================================================

shape_df = pd.DataFrame(
    {
        "metric": ["rows", "columns"],
        "value": [df.shape[0], df.shape[1]],
    }
)
shape_df.to_csv(TABLE_DIR / "dataset_shape.csv", index=False)

columns_df = pd.DataFrame({"column": df.columns})
columns_df.to_csv(TABLE_DIR / "columns.csv", index=False)


# ============================================================
# Class distribution
# ============================================================

label_counts = df["pathogenicity_label"].value_counts(dropna=False)
label_percentages = (
    df["pathogenicity_label"]
    .value_counts(normalize=True, dropna=False)
    .mul(100)
)

label_distribution = pd.DataFrame(
    {
        "count": label_counts,
        "percentage": label_percentages,
    }
)

label_distribution.to_csv(
    TABLE_DIR / "label_distribution.csv"
)

plt.figure(figsize=(7, 5))
label_counts.plot(kind="bar")
plt.title("Pathogenicity Class Distribution")
plt.xlabel("Pathogenicity Label")
plt.ylabel("Number of Genomes")
save_figure("label_distribution.png")


# ============================================================
# Taxonomic diversity
# ============================================================

taxonomic_summary = pd.DataFrame(
    {
        "level": ["species", "genus", "family"],
        "unique_count": [
            df["species"].nunique(dropna=True),
            df["genus"].nunique(dropna=True),
            df["family"].nunique(dropna=True),
        ],
    }
)

taxonomic_summary.to_csv(
    TABLE_DIR / "taxonomic_summary.csv",
    index=False,
)


# ============================================================
# Missing values
# ============================================================

missing = (
    df.isna()
    .sum()
    .sort_values(ascending=False)
    .rename("missing_count")
    .to_frame()
)

missing["missing_percentage"] = (
    missing["missing_count"] / len(df) * 100
)

missing.to_csv(TABLE_DIR / "missing_values.csv")


# ============================================================
# Species × class
# ============================================================

species_class = pd.crosstab(
    df["species"],
    df["pathogenicity_label"],
)

species_class["total"] = species_class.sum(axis=1)
species_class = species_class.sort_values(
    "total",
    ascending=False,
)

species_class.to_csv(
    TABLE_DIR / "species_class_distribution.csv"
)


# Species containing BOTH classes
if {"HP", "NHP"}.issubset(species_class.columns):
    mixed_species = species_class[
        (species_class["HP"] > 0)
        & (species_class["NHP"] > 0)
    ].copy()

    mixed_species.to_csv(
        TABLE_DIR / "mixed_class_species.csv"
    )
else:
    mixed_species = pd.DataFrame()


# ============================================================
# Genus × class
# ============================================================

genus_class = pd.crosstab(
    df["genus"],
    df["pathogenicity_label"],
)

genus_class["total"] = genus_class.sum(axis=1)
genus_class = genus_class.sort_values(
    "total",
    ascending=False,
)

genus_class.to_csv(
    TABLE_DIR / "genus_class_distribution.csv"
)


# Genera containing BOTH classes
if {"HP", "NHP"}.issubset(genus_class.columns):
    mixed_genera = genus_class[
        (genus_class["HP"] > 0)
        & (genus_class["NHP"] > 0)
    ].copy()

    mixed_genera.to_csv(
        TABLE_DIR / "mixed_class_genera.csv"
    )
else:
    mixed_genera = pd.DataFrame()


# ============================================================
# GC content statistics
# ============================================================

if "gc_content" in df.columns:
    gc_stats = (
        df.groupby("pathogenicity_label")["gc_content_numeric"]
        .describe()
    )

    gc_stats.to_csv(
        TABLE_DIR / "gc_statistics.csv"
    )

    plt.figure(figsize=(7, 5))
    plot_df = df[["pathogenicity_label", "gc_content_numeric"]].dropna()

    plot_df.boxplot(
        column="gc_content_numeric",
        by="pathogenicity_label",
    )
    plt.title("GC Content by Pathogenicity")
    plt.suptitle("")
    plt.xlabel("Pathogenicity Label")
    plt.ylabel("GC Content")
    save_figure("gc_by_class.png")


# ============================================================
# Genome length statistics
# ============================================================

if "genome_length" in df.columns:
    length_stats = (
        df.groupby("pathogenicity_label")["genome_length_numeric"]
        .describe()
    )

    length_stats.to_csv(
        TABLE_DIR / "genome_length_statistics.csv"
    )

    plt.figure(figsize=(7, 5))
    plot_df = df[["pathogenicity_label", "genome_length_numeric"]].dropna()

    plot_df.boxplot(
        column="genome_length_numeric",
        by="pathogenicity_label",
    )
    plt.title("Genome Length by Pathogenicity")
    plt.suptitle("")
    plt.xlabel("Pathogenicity Label")
    plt.ylabel("Genome Length")
    save_figure("genome_length_by_class.png")


# ============================================================
# Summary report
# ============================================================

report_lines = []

report_lines.append("# BacSPaD Preliminary Dataset Audit")
report_lines.append("")
report_lines.append("## 1. Dataset")
report_lines.append("")
report_lines.append(f"- Source file: `{DATA_PATH.relative_to(PROJECT_ROOT)}`")
report_lines.append(f"- Number of genomes: **{df.shape[0]:,}**")
report_lines.append(f"- Number of columns: **{df.shape[1]}**")
report_lines.append("")

report_lines.append("## 2. Class distribution")
report_lines.append("")
report_lines.append("| Label | Count | Percentage |")
report_lines.append("|---|---:|---:|")

for label, row in label_distribution.iterrows():
    report_lines.append(
        f"| {label} | {int(row['count']):,} | "
        f"{row['percentage']:.2f}% |"
    )

report_lines.append("")

report_lines.append("## 3. Taxonomic diversity")
report_lines.append("")
report_lines.append(
    f"- Unique species: **{df['species'].nunique(dropna=True):,}**"
)
report_lines.append(
    f"- Unique genera: **{df['genus'].nunique(dropna=True):,}**"
)
report_lines.append(
    f"- Unique families: **{df['family'].nunique(dropna=True):,}**"
)
report_lines.append("")

report_lines.append("## 4. Species containing both classes")
report_lines.append("")

if len(mixed_species) > 0:
    report_lines.append(
        f"Number of species containing both HP and NHP genomes: "
        f"**{len(mixed_species):,}**"
    )
    report_lines.append("")
    report_lines.append(
        "These species are potentially useful for constructing "
        "taxonomically controlled experiments."
    )
else:
    report_lines.append(
        "No species containing both classes were detected."
    )

report_lines.append("")

report_lines.append("## 5. Genera containing both classes")
report_lines.append("")

if len(mixed_genera) > 0:
    report_lines.append(
        f"Number of genera containing both HP and NHP genomes: "
        f"**{len(mixed_genera):,}**"
    )
    report_lines.append("")
    report_lines.append(
        "These genera may provide useful candidates for "
        "controlled pathogenicity experiments."
    )
else:
    report_lines.append(
        "No genera containing both classes were detected."
    )

report_lines.append("")

report_lines.append("## 6. GC content")
report_lines.append("")

if "gc_content" in df.columns:
    for label, row in gc_stats.iterrows():
        report_lines.append(
            f"- **{label}**: mean={row['mean']:.3f}, "
            f"median={row['50%']:.3f}, "
            f"std={row['std']:.3f}"
        )
else:
    report_lines.append(
        "GC-content column was not found."
    )

report_lines.append("")

report_lines.append("## 7. Genome length")
report_lines.append("")

if "genome_length" in df.columns:
    for label, row in length_stats.iterrows():
        report_lines.append(
            f"- **{label}**: mean={row['mean']:.1f}, "
            f"median={row['50%']:.1f}, "
            f"std={row['std']:.1f}"
        )
else:
    report_lines.append(
        "Genome-length column was not found."
    )

report_lines.append("")

report_lines.append("## 8. Numeric metadata conversion")
report_lines.append("")
for column in ["gc_content", "genome_length", "checkm_compl_final", "checkm_contam_final"]:
    numeric_column = f"{column}_numeric"
    if numeric_column in df.columns:
        valid = int(df[numeric_column].notna().sum())
        invalid = int(df[column].notna().sum() - valid)
        report_lines.append(
            f"- `{column}`: {valid:,} numeric values; "
            f"{invalid:,} non-convertible non-missing values."
        )
report_lines.append("")
report_lines.append("## 9. Data completeness")
report_lines.append("")
report_lines.append(
    "The complete missing-value table is stored in "
    "`tables/missing_values.csv`."
)
report_lines.append("")

report_lines.append("## 10. Important interpretation")
report_lines.append("")
report_lines.append(
    "This report is a dataset audit, not an ML result. "
    "It should be used to identify class imbalance, "
    "taxonomic structure, and potential confounders before "
    "selecting the pilot genomes or training classifiers."
)
report_lines.append("")

report_lines.append("## 11. Generated artifacts")
report_lines.append("")
report_lines.append("- `tables/` — numerical summaries and distributions")
report_lines.append("- `figures/` — dataset audit plots")
report_lines.append("- `reports/` — human-readable analysis reports")
report_lines.append("")

report_path = REPORT_DIR / "01_initial_dataset_audit.md"

with open(report_path, "w", encoding="utf-8") as f:
    f.write("\n".join(report_lines))


# ============================================================
# Terminal summary
# ============================================================

print("=" * 60)
print("BacSPaD dataset audit complete")
print("=" * 60)

print(f"Dataset: {df.shape[0]:,} genomes × {df.shape[1]:,} columns")
print("\nLabels:")
print(label_distribution)

print("\nTaxonomy:")
print(
    f"  Species: {df['species'].nunique(dropna=True):,}\n"
    f"  Genera:  {df['genus'].nunique(dropna=True):,}\n"
    f"  Families:{df['family'].nunique(dropna=True):,}"
)

print(
    f"\nMixed-class species: {len(mixed_species):,}"
    f"\nMixed-class genera:  {len(mixed_genera):,}"
)

print("\nResults written to:")
print(f"  {ANALYSIS_DIR}")
print(f"\nMain report:")
print(f"  {report_path}")
