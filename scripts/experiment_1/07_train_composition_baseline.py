
#!/usr/bin/env python3

"""
Experiment 1: Nucleotide-composition baseline.

Evaluates Logistic Regression, Linear SVM and Random Forest
using genome-level 5-fold cross-validation.

The held-out test set is never loaded.
"""

import os
import time
import numpy as np
import pandas as pd

from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.svm import LinearSVC
from sklearn.ensemble import RandomForestClassifier

from sklearn.metrics import (
    accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
)


# --------------------------------------------------
# Configuration
# --------------------------------------------------

DATA_FILE = (
    "data/processed/experiment_1/train/"
    "composition_features.csv"
)

FOLD_FILE = (
    "data/metadata/ecoli/experiment_1/cv_folds.csv"
)

OUTPUT_DIR = "analysis/experiment_1"

FEATURE_COLUMNS = [
    "A_freq",
    "C_freq",
    "G_freq",
    "T_freq",
    "ambiguous_fraction",
]

RANDOM_STATE = 42

os.makedirs(OUTPUT_DIR, exist_ok=True)


# --------------------------------------------------
# Load data
# --------------------------------------------------

df = pd.read_csv(DATA_FILE)
folds = pd.read_csv(FOLD_FILE)

fold_columns = [
    col for col in folds.columns
    if "fold" in col.lower()
]

if len(fold_columns) != 1:
    raise ValueError(
        f"Expected one fold column: {fold_columns}"
    )

fold_column = fold_columns[0]

if not set(FEATURE_COLUMNS).issubset(df.columns):
    raise ValueError("Missing composition features.")

if df["window_id"].duplicated().any():
    raise ValueError("Duplicate window IDs.")

if folds["sample_id"].duplicated().any():
    raise ValueError("Duplicate CV genome assignments.")

fold_map = dict(
    zip(
        folds["sample_id"],
        folds[fold_column].astype(int)
    )
)

genome_ids = df["sample_id"].to_numpy()

if not set(genome_ids).issubset(fold_map):
    raise ValueError("Some genomes have no CV assignment.")

X = df[FEATURE_COLUMNS].to_numpy(dtype=np.float64)

y = df["pathogenicity_label"].map({
    "NHP": 0,
    "HP": 1
}).to_numpy(dtype=int)

if not np.isfinite(X).all():
    raise ValueError("Invalid values in feature matrix.")

if np.isnan(y).any():
    raise ValueError("Unexpected labels.")

unique_folds = sorted(folds[fold_column].unique())

print("Composition baseline")
print(f"Windows: {len(df)}")
print(f"Genomes: {df['sample_id'].nunique()}")
print(f"Features: {len(FEATURE_COLUMNS)}")
print(f"Folds: {unique_folds}")


# --------------------------------------------------
# Models
# --------------------------------------------------

def create_models():

    return {
        "Logistic Regression": Pipeline([
            ("scaler", StandardScaler()),
            ("classifier", LogisticRegression(
                solver="liblinear",
                max_iter=2000,
                random_state=RANDOM_STATE
            ))
        ]),

        "Linear SVM": Pipeline([
            ("scaler", StandardScaler()),
            ("classifier", LinearSVC(
                max_iter=5000,
                random_state=RANDOM_STATE
            ))
        ]),

        "Random Forest": RandomForestClassifier(
            n_estimators=60,
            max_depth=18,
            min_samples_leaf=5,
            max_features="sqrt",
            random_state=RANDOM_STATE,
            n_jobs=-1
        )
    }


# --------------------------------------------------
# Cross-validation
# --------------------------------------------------

results = []
all_predictions = []

for model_name, model in create_models().items():

    print(f"\nModel: {model_name}", flush=True)

    start = time.time()
    genome_predictions = []

    for fold in unique_folds:

        validation_genomes = [
            genome
            for genome, assigned_fold in fold_map.items()
            if assigned_fold == fold
        ]

        validation_mask = np.isin(
            genome_ids, validation_genomes
        )

        training_mask = ~validation_mask

        X_train = X[training_mask]
        y_train = y[training_mask]
        X_val = X[validation_mask]

        train_genomes = genome_ids[training_mask]
        val_genomes = genome_ids[validation_mask]

        # Equal total training weight per genome.
        counts = pd.Series(train_genomes).value_counts()

        weights = np.array([
            1.0 / counts[genome]
            for genome in train_genomes
        ])

        weights *= len(weights) / weights.sum()

        if isinstance(model, Pipeline):
            model.fit(
                X_train,
                y_train,
                classifier__sample_weight=weights
            )
        else:
            model.fit(
                X_train,
                y_train,
                sample_weight=weights
            )

        if model_name == "Linear SVM":
            scores = model.decision_function(X_val)
        else:
            scores = model.predict_proba(X_val)[:, 1]

        fold_predictions = pd.DataFrame({
            "sample_id": val_genomes,
            "score": scores,
            "label": y[validation_mask]
        })

        aggregated = fold_predictions.groupby(
            "sample_id"
        ).agg(
            score=("score", "mean"),
            label=("label", "first"),
            label_count=("label", "nunique")
        )

        if (aggregated["label_count"] != 1).any():
            raise ValueError("Inconsistent genome labels.")

        for sample_id, row in aggregated.iterrows():

            genome_predictions.append({
                "sample_id": sample_id,
                "score": row["score"],
                "label": int(row["label"]),
                "fold": fold
            })

        print(f"  Fold {fold} completed.", flush=True)

    predictions = pd.DataFrame(genome_predictions)

    if len(predictions) != len(fold_map):
        raise ValueError("Incorrect genome prediction count.")

    if predictions["sample_id"].nunique() != len(fold_map):
        raise ValueError("Duplicate genome predictions.")

    y_true = predictions["label"].to_numpy()
    y_score = predictions["score"].to_numpy()

    threshold = 0.0 if model_name == "Linear SVM" else 0.5
    y_pred = (y_score >= threshold).astype(int)

    metrics = {
        "representation": "Composition",
        "model": model_name,
        "accuracy": accuracy_score(y_true, y_pred),
        "precision": precision_score(
            y_true, y_pred, zero_division=0
        ),
        "recall": recall_score(
            y_true, y_pred, zero_division=0
        ),
        "f1": f1_score(
            y_true, y_pred, zero_division=0
        ),
        "roc_auc": roc_auc_score(y_true, y_score),
        "genomes_evaluated": len(predictions)
    }

    results.append(metrics)

    predictions["representation"] = "Composition"
    predictions["model"] = model_name

    all_predictions.append(predictions)

    print(
        f"Accuracy: {metrics['accuracy']:.4f} | "
        f"F1: {metrics['f1']:.4f} | "
        f"ROC-AUC: {metrics['roc_auc']:.4f}",
        flush=True
    )

    print(
        f"Elapsed: {time.time() - start:.1f} seconds"
    )


# --------------------------------------------------
# Save results and comparison
# --------------------------------------------------

results_df = pd.DataFrame(results)

predictions_df = pd.concat(
    all_predictions,
    ignore_index=True
)

results_path = os.path.join(
    OUTPUT_DIR,
    "composition_cv_results.csv"
)

predictions_path = os.path.join(
    OUTPUT_DIR,
    "composition_cv_genome_predictions.csv"
)

results_df.to_csv(results_path, index=False)

predictions_df.to_csv(
    predictions_path,
    index=False
)

# Combine with the previously completed k-mer results.
kmer_results_path = os.path.join(
    OUTPUT_DIR,
    "baseline_cv_results.csv"
)

if os.path.isfile(kmer_results_path):

    kmer_results = pd.read_csv(kmer_results_path)

    comparison = pd.concat(
        [kmer_results, results_df],
        ignore_index=True
    )

    comparison.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "representation_comparison.csv"
        ),
        index=False
    )

    print("\nREPRESENTATION COMPARISON")
    print(
        comparison.sort_values(
            "roc_auc",
            ascending=False
        ).to_string(index=False)
    )

print("\nComposition baseline completed.")
