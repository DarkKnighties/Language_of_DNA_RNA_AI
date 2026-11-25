from pathlib import Path
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]

MANIFEST = (
    PROJECT_ROOT
    / "data"
    / "metadata"
    / "ecoli"
    / "ecoli_100_manifest.csv"
)

df = pd.read_csv(MANIFEST, low_memory=False)

print("=" * 70)
print("E. COLI MIDSEM ACCESSION AUDIT")
print("=" * 70)

print(f"\nTotal genomes: {len(df)}")

columns_to_check = [
    "genome_id",
    "genome_name",
    "pathogenicity_label",
    "assembly_accession",
    "refseq_accessions",
    "genbank_accessions",
]

for col in columns_to_check:
    if col not in df.columns:
        print(f"\n{col}: COLUMN NOT FOUND")
        continue

    non_null = df[col].notna().sum()
    non_empty = (
        df[col]
        .fillna("")
        .astype(str)
        .str.strip()
        .ne("")
        .sum()
    )

    print(f"\n{col}")
    print(f"  non-null:  {non_null}/{len(df)}")
    print(f"  non-empty: {non_empty}/{len(df)}")

    print("  examples:")
    print(
        df[col]
        .dropna()
        .astype(str)
        .head(5)
        .to_string(index=False)
    )


# ------------------------------------------------------------
# Show a compact table of the fields we care about
# ------------------------------------------------------------

available = [
    c for c in columns_to_check
    if c in df.columns
]

print("\n" + "=" * 70)
print("ACCESSION TABLE")
print("=" * 70)

print(df[available].to_string(index=False))


# ------------------------------------------------------------
# Save audit
# ------------------------------------------------------------

output = (
    PROJECT_ROOT
    / "analysis"
    / "ecoli"
    / "sequence_qc"
    / "ecoli_accession_audit.csv"
)

output.parent.mkdir(parents=True, exist_ok=True)

df[available].to_csv(output, index=False)

print(f"\nSaved audit to:")
print(output)