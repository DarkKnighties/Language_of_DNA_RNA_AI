#!/usr/bin/env python3
"""Create leakage-safe genome-level train/test manifests for Experiment 1."""

from pathlib import Path
import pandas as pd
from sklearn.model_selection import train_test_split

ROOT = Path(__file__).resolve().parents[2]
SOURCE_MANIFEST = ROOT / "data/metadata/ecoli/genome_manifest.csv"
METADATA_DIR = ROOT / "data/metadata/ecoli/experiment_1"
PROCESSED_DIR = ROOT / "data/processed/experiment_1"

RANDOM_STATE = 42
TEST_SIZE = 0.20
EXPECTED_COUNTS = {"HP": 50, "NHP": 50}


def main():
    if not SOURCE_MANIFEST.exists():
        raise FileNotFoundError(f"Source manifest not found: {SOURCE_MANIFEST}")

    df = pd.read_csv(SOURCE_MANIFEST, dtype={"sample_id": str, "genome_id": str})

    required = {"sample_id", "pathogenicity_label"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Manifest is missing columns: {sorted(missing)}")
    if df["sample_id"].isna().any() or df["sample_id"].duplicated().any():
        raise ValueError("sample_id values must be present and unique.")
    if df["pathogenicity_label"].isna().any():
        raise ValueError("Missing pathogenicity labels found.")

    observed = df["pathogenicity_label"].value_counts().to_dict()
    if observed != EXPECTED_COUNTS:
        raise ValueError(
            f"Expected exactly {EXPECTED_COUNTS} genomes, found {observed}. "
            "Refusing to create an unexpected split."
        )

    train_df, test_df = train_test_split(
        df,
        test_size=TEST_SIZE,
        random_state=RANDOM_STATE,
        stratify=df["pathogenicity_label"],
    )

    train_df = train_df.sort_values("sample_id").reset_index(drop=True)
    test_df = test_df.sort_values("sample_id").reset_index(drop=True)

    # Explicitly verify genome-level separation and class balance.
    overlap = set(train_df["sample_id"]) & set(test_df["sample_id"])
    if overlap:
        raise RuntimeError(f"Train/test leakage detected: {sorted(overlap)}")

    expected_train = {"HP": 40, "NHP": 40}
    expected_test = {"HP": 10, "NHP": 10}
    if train_df["pathogenicity_label"].value_counts().to_dict() != expected_train:
        raise RuntimeError("Unexpected training class distribution.")
    if test_df["pathogenicity_label"].value_counts().to_dict() != expected_test:
        raise RuntimeError("Unexpected test class distribution.")

    METADATA_DIR.mkdir(parents=True, exist_ok=True)
    (PROCESSED_DIR / "train").mkdir(parents=True, exist_ok=True)
    (PROCESSED_DIR / "test").mkdir(parents=True, exist_ok=True)

    train_path = METADATA_DIR / "train_manifest.csv"
    test_path = METADATA_DIR / "test_manifest.csv"
    train_df.to_csv(train_path, index=False)
    test_df.to_csv(test_path, index=False)

    print("Genome-level split created successfully.")
    print(f"Train manifest: {train_path}")
    print(f"Test manifest:  {test_path}")
    print("\nTraining genomes:")
    print(train_df["pathogenicity_label"].value_counts().sort_index().to_string())
    print("\nTest genomes:")
    print(test_df["pathogenicity_label"].value_counts().sort_index().to_string())
    print("\nTrain/test sample_id overlap:", len(overlap))
    print(f"\nCreated processing directories:\n  {PROCESSED_DIR / 'train'}\n  {PROCESSED_DIR / 'test'}")


if __name__ == "__main__":
    main()