from pathlib import Path
import pandas as pd


# ============================================================
# Configuration
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]

INPUT_FILE = PROJECT_ROOT / "data" / "raw" / "bacspad" / "Genomes_labeled.csv"

OUTPUT_DIR = PROJECT_ROOT / "data" / "metadata" / "ecoli"

SEED = 42
N_PER_CLASS = 50


# ============================================================
# Load dataset
# ============================================================

print(f"Reading dataset:\n{INPUT_FILE}")

df = pd.read_csv(INPUT_FILE, low_memory=False)

print(f"Original dataset: {len(df)} rows")


# ============================================================
# Inspect column names
# ============================================================

print("\nColumns:")
for column in df.columns:
    print(f"  {column}")


# ============================================================
# Find the relevant columns
# ============================================================

# Change these if your CSV uses different names.
SPECIES_COLUMN = "species"

# The audit showed the pathogenicity labels are HP / NHP.
LABEL_COLUMN = "pathogenicity_label"

if LABEL_COLUMN not in df.columns:
    # Try to automatically find a likely label column
    possible_labels = [
        col for col in df.columns
        if "path" in col.lower()
        or "label" in col.lower()
        or "class" in col.lower()
    ]

    print("\nCould not find the expected label column:", LABEL_COLUMN)
    print("Possible candidates:", possible_labels)

    raise ValueError(
        f"Please set LABEL_COLUMN to the correct column name. "
        f"Possible candidates: {possible_labels}"
    )


if SPECIES_COLUMN not in df.columns:
    raise ValueError(
        f"Could not find species column '{SPECIES_COLUMN}'. "
        f"Check the printed column list."
    )


# ============================================================
# Keep only Escherichia coli
# ============================================================

ecoli = df[
    df[SPECIES_COLUMN]
    .astype(str)
    .str.strip()
    .str.lower()
    == "escherichia coli"
].copy()

print(f"\nE. coli rows: {len(ecoli)}")


# ============================================================
# Keep only HP and NHP
# ============================================================

ecoli[LABEL_COLUMN] = (
    ecoli[LABEL_COLUMN]
    .astype(str)
    .str.strip()
    .str.upper()
)

ecoli = ecoli[
    ecoli[LABEL_COLUMN].isin(["HP", "NHP"])
].copy()


print("\nE. coli class distribution:")
print(ecoli[LABEL_COLUMN].value_counts())


# ============================================================
# Check that enough genomes exist
# ============================================================

hp = ecoli[ecoli[LABEL_COLUMN] == "HP"]
nhp = ecoli[ecoli[LABEL_COLUMN] == "NHP"]

if len(hp) < N_PER_CLASS:
    raise ValueError(
        f"Only {len(hp)} HP E. coli genomes available. "
        f"Need {N_PER_CLASS}."
    )

if len(nhp) < N_PER_CLASS:
    raise ValueError(
        f"Only {len(nhp)} NHP E. coli genomes available. "
        f"Need {N_PER_CLASS}."
    )


# ============================================================
# Randomly select 50 HP + 50 NHP
# ============================================================

hp_sample = hp.sample(
    n=N_PER_CLASS,
    random_state=SEED
)

nhp_sample = nhp.sample(
    n=N_PER_CLASS,
    random_state=SEED
)


# Combine them

selected = pd.concat(
    [hp_sample, nhp_sample],
    ignore_index=True
)


# Shuffle the final dataset

selected = selected.sample(
    frac=1,
    random_state=SEED
).reset_index(drop=True)


# Add an explicit midsem ID

selected.insert(
    0,
    "midsem_id",
    [f"ECOLI_{i:03d}" for i in range(1, len(selected) + 1)]
)


# ============================================================
# Create output directory
# ============================================================

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)


# ============================================================
# Save complete manifest
# ============================================================

manifest_file = OUTPUT_DIR / "ecoli_100_manifest.csv"

selected.to_csv(
    manifest_file,
    index=False
)


# ============================================================
# Save class-specific files
# ============================================================

hp_output = OUTPUT_DIR / "ecoli_hp_50.csv"
nhp_output = OUTPUT_DIR / "ecoli_nhp_50.csv"

selected[
    selected[LABEL_COLUMN] == "HP"
].to_csv(
    hp_output,
    index=False
)

selected[
    selected[LABEL_COLUMN] == "NHP"
].to_csv(
    nhp_output,
    index=False
)


# ============================================================
# Print final summary
# ============================================================

print("\n" + "=" * 60)
print("MIDSEM E. COLI DATASET")
print("=" * 60)

print(f"Total genomes : {len(selected)}")
print(f"HP genomes    : {(selected[LABEL_COLUMN] == 'HP').sum()}")
print(f"NHP genomes   : {(selected[LABEL_COLUMN] == 'NHP').sum()}")

print("\nOutput files:")

print(f"  {manifest_file}")
print(f"  {hp_output}")
print(f"  {nhp_output}")

print("\nRandom seed:", SEED)

print("\nFinal class distribution:")
print(selected[LABEL_COLUMN].value_counts())

print("\nDataset selection complete.")