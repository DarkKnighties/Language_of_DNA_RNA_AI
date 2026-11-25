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

DOWNLOAD_DIR = (
    PROJECT_ROOT
    / "data"
    / "genomes"
    / "ecoli"
)

METADATA_DIR = (
    PROJECT_ROOT
    / "data"
    / "metadata"
    / "ecoli"
)

ASSEMBLY_FILE = METADATA_DIR / "assembly_accessions.txt"
FALLBACK_FILE = METADATA_DIR / "genbank_fallback.csv"

# ------------------------------------------------------------
# Load manifest
# ------------------------------------------------------------

df = pd.read_csv(MANIFEST, low_memory=False)

print(f"Loaded {len(df)} genomes")


# ------------------------------------------------------------
# Normalize missing values
# ------------------------------------------------------------

def valid(value):
    if pd.isna(value):
        return False

    value = str(value).strip()

    return value != "" and value.lower() != "nan"


# ------------------------------------------------------------
# Create output directory
# ------------------------------------------------------------

DOWNLOAD_DIR.mkdir(
    parents=True,
    exist_ok=True
)


# ------------------------------------------------------------
# Assembly accessions
# ------------------------------------------------------------

assembly_df = df[
    df["assembly_accession"].apply(valid)
].copy()

assembly_accessions = (
    assembly_df["assembly_accession"]
    .astype(str)
    .str.strip()
    .drop_duplicates()
    .tolist()
)


with open(ASSEMBLY_FILE, "w") as f:
    for accession in assembly_accessions:
        f.write(accession + "\n")


# ------------------------------------------------------------
# Genomes without assembly accession
# ------------------------------------------------------------

fallback_df = df[
    ~df["assembly_accession"].apply(valid)
].copy()


fallback_columns = [
    "midsem_id",
    "genome_id",
    "genome_name",
    "pathogenicity_label",
    "assembly_accession",
    "genbank_accessions",
]


fallback_df[fallback_columns].to_csv(
    FALLBACK_FILE,
    index=False
)


# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

print()
print("=" * 60)
print("ECOLI DOWNLOAD PREPARATION")
print("=" * 60)

print(f"Total selected genomes       : {len(df)}")
print(f"Assembly-accession genomes  : {len(assembly_df)}")
print(f"GenBank fallback genomes    : {len(fallback_df)}")

print()
print("Assembly accession file:")
print(ASSEMBLY_FILE)

print()
print("Fallback file:")
print(FALLBACK_FILE)

print()
print("Assembly accessions:")
for accession in assembly_accessions:
    print(" ", accession)

print()
print("Fallback genomes:")
print(
    fallback_df[
        ["midsem_id", "genome_name", "genbank_accessions"]
    ].to_string(index=False)
)