#!/usr/bin/env python3
"""
Experiment 1: Create genome-level stratified cross-validation folds.

Each training genome is assigned to exactly one validation fold.
For a given fold, genomes assigned to that fold are validation genomes;
all other training genomes are training genomes.

The held-out test manifest is checked for overlap but is never used
to construct the folds.
"""

import argparse
from pathlib import Path

import pandas as pd
from sklearn.model_selection import StratifiedKFold


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_TRAIN_MANIFEST = (
    PROJECT_ROOT / "data/metadata/ecoli/experiment_1/train_manifest.csv"
)
DEFAULT_TEST_MANIFEST = (
    PROJECT_ROOT / "data/metadata/ecoli/experiment_1/test_manifest.csv"
)
DEFAULT_OUTPUT = (
    PROJECT_ROOT / "data/metadata/ecoli/experiment_1/cv_folds.csv"
)

SEED = 42
N_SPLITS = 5


def resolve_path(path: str | Path) -> Path:
    path = Path(path)
    return path if path.is_absolute() else PROJECT_ROOT / path


def main():
    parser = argparse.ArgumentParser(
        description="Assign stratified CV folds at genome level."
    )
    parser.add_argument(
        "--train-manifest",
        default=str(DEFAULT_TRAIN_MANIFEST),
        help="Training genome manifest.",
    )
    parser.add_argument(
        "--test-manifest",
        default=str(DEFAULT_TEST_MANIFEST),
        help="Held-out test genome manifest (used only for overlap checks).",
    )
    parser.add_argument(
        "--output",
        default=str(DEFAULT_OUTPUT),
        help="Output CSV containing one fold assignment per training genome.",
    )
    args = parser.parse_args()

    train_path = resolve_path(args.train_manifest)
    test_path = resolve_path(args.test_manifest)
    output_path = resolve_path(args.output)

    if not train_path.is_file():
        raise FileNotFoundError(f"Training manifest not found: {train_path}")
    if not test_path.is_file():
        raise FileNotFoundError(f"Test manifest not found: {test_path}")

    train = pd.read_csv(train_path, dtype={"sample_id": str})
    test = pd.read_csv(test_path, dtype={"sample_id": str})

    required = {"sample_id", "pathogenicity_label"}
    for name, frame in (("training", train), ("test", test)):
        missing = required - set(frame.columns)
        if missing:
            raise ValueError(f"{name} manifest missing columns: {sorted(missing)}")
        if frame["sample_id"].isna().any() or frame["sample_id"].duplicated().any():
            raise ValueError(f"{name} manifest has missing or duplicate sample_id values.")
        if frame["pathogenicity_label"].isna().any():
            raise ValueError(f"{name} manifest has missing labels.")

    train_ids = set(train["sample_id"])
    test_ids = set(test["sample_id"])
    overlap = train_ids & test_ids
    if overlap:
        raise ValueError(f"Train/test genome overlap detected: {sorted(overlap)}")

    labels = set(train["pathogenicity_label"])
    if labels != {"HP", "NHP"}:
        raise ValueError(f"Unexpected training labels: {labels}")

    class_counts = train["pathogenicity_label"].value_counts()
    if (class_counts < N_SPLITS).any():
        raise ValueError(
            f"Each class needs at least {N_SPLITS} genomes; got {class_counts.to_dict()}"
        )

    splitter = StratifiedKFold(
        n_splits=N_SPLITS,
        shuffle=True,
        random_state=SEED,
    )

    fold_assignment = pd.Series(index=train.index, dtype="int64", name="cv_fold")

    for fold_number, (_, validation_indices) in enumerate(
        splitter.split(train["sample_id"], train["pathogenicity_label"]),
        start=1,
    ):
        fold_assignment.iloc[validation_indices] = fold_number

    output_columns = [
        column for column in
        ["sample_id", "genome_id", "pathogenicity_label", "assembly_accession"]
        if column in train.columns
    ]

    result = train[output_columns].copy()
    result["cv_fold"] = fold_assignment.astype("int64").to_numpy()
    result = result.sort_values("sample_id").reset_index(drop=True)

    # Verify every training genome appears exactly once and each fold is balanced.
    if len(result) != len(train) or result["sample_id"].nunique() != len(train):
        raise RuntimeError("Fold assignment does not contain each training genome exactly once.")

    fold_counts = pd.crosstab(result["cv_fold"], result["pathogenicity_label"])
    expected_folds = set(range(1, N_SPLITS + 1))
    if set(result["cv_fold"]) != expected_folds:
        raise RuntimeError("Unexpected fold numbers were generated.")
    if not (fold_counts == fold_counts.iloc[0]).all().all():
        raise RuntimeError(f"Fold class balance is inconsistent:\n{fold_counts}")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output_path, index=False)

    print("=" * 68)
    print("EXPERIMENT 1: GENOME-LEVEL CROSS-VALIDATION FOLDS")
    print("=" * 68)
    print(f"Training genomes: {len(train)}")
    print(f"Held-out test genomes: {len(test)}")
    print(f"Train/test overlap: {len(overlap)}")
    print(f"Folds: {N_SPLITS}")
    print(f"Random seed: {SEED}")
    print("\nValidation genomes per fold:")
    print(fold_counts.to_string())
    print("\nPer-fold interpretation:")
    for fold in range(1, N_SPLITS + 1):
        validation_count = int((result["cv_fold"] == fold).sum())
        training_count = len(result) - validation_count
        print(
            f"Fold {fold}: {training_count} training genomes, "
            f"{validation_count} validation genomes"
        )

    print(f"\nFold manifest written to:\n{output_path}")
    print("\nCV FOLD CREATION COMPLETE")


if __name__ == "__main__":
    main()
