
import os
import time
import warnings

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

warnings.filterwarnings("ignore")

# --------------------------------------------------
# Configuration
# --------------------------------------------------

DATA_DIR = "data/processed/experiment_1/train"
FOLD_FILE = "data/metadata/ecoli/experiment_1/cv_folds.csv"
OUTPUT_DIR = "analysis/experiment_1"

K_VALUES = [3, 4, 6]
RANDOM_STATE = 42

os.makedirs(OUTPUT_DIR, exist_ok=True)


# --------------------------------------------------
# Load and validate CV assignments
# --------------------------------------------------

folds = pd.read_csv(FOLD_FILE)

fold_columns = [
    col for col in folds.columns
    if "fold" in col.lower()
]

if len(fold_columns) != 1:
    raise ValueError(
        f"Expected one fold column, found: {fold_columns}"
    )

fold_column = fold_columns[0]

folds = folds[["sample_id", fold_column]].copy()
folds[fold_column] = folds[fold_column].astype(int)

if folds["sample_id"].duplicated().any():
    raise ValueError("Duplicate genome assignments found.")

fold_map = dict(
    zip(folds["sample_id"], folds[fold_column])
)

unique_folds = sorted(folds[fold_column].unique())

print(f"Genomes: {len(fold_map)}")
print(f"Folds: {unique_folds}")


# --------------------------------------------------
# Model definitions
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

for k in K_VALUES:

    print(f"\n{'=' * 55}")
    print(f"REPRESENTATION: {k}-MER")
    print(f"{'=' * 55}", flush=True)

    filepath = os.path.join(
        DATA_DIR,
        f"kmer_features_k{k}_ml_ready.csv"
    )

    df = pd.read_csv(filepath)

    feature_columns = [
        col for col in df.columns
        if col.startswith("kmer_")
    ]

    X = df[feature_columns].to_numpy(dtype=np.float32)

    y = df["pathogenicity_label"].map({
        "NHP": 0,
        "HP": 1
    }).to_numpy(dtype=int)

    genome_ids = df["sample_id"].to_numpy()

    if not set(genome_ids).issubset(fold_map):
        raise ValueError("Missing CV assignments.")

    print(
        f"Windows: {len(df)} | "
        f"Genomes: {len(set(genome_ids))} | "
        f"Features: {len(feature_columns)}",
        flush=True
    )

    for model_name, model in create_models().items():

        print(f"\nModel: {model_name}", flush=True)
        start = time.time()

        genome_predictions = []

        for fold in unique_folds:

            validation_genomes = [
                genome for genome, assigned_fold
                in fold_map.items()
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

            # Equal total weight for every training genome.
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

            fold_df = pd.DataFrame({
                "sample_id": val_genomes,
                "score": scores,
                "label": y[validation_mask]
            })

            # Aggregate predictions at genome level.
            aggregated = fold_df.groupby("sample_id").agg(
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

            print(
                f"  Fold {fold} completed.",
                flush=True
            )

        predictions = pd.DataFrame(genome_predictions)

        if len(predictions) != len(fold_map):
            raise ValueError("Incorrect number of genome predictions.")

        if predictions["sample_id"].nunique() != len(fold_map):
            raise ValueError("Duplicate genome predictions.")

        y_true = predictions["label"].to_numpy()
        y_score = predictions["score"].to_numpy()

        threshold = 0.0 if model_name == "Linear SVM" else 0.5
        y_pred = (y_score >= threshold).astype(int)

        metrics = {
            "representation": f"{k}-mer",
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

        predictions["representation"] = f"{k}-mer"
        predictions["model"] = model_name

        all_predictions.append(predictions)

        print(
            f"Accuracy: {metrics['accuracy']:.4f} | "
            f"F1: {metrics['f1']:.4f} | "
            f"ROC-AUC: {metrics['roc_auc']:.4f}",
            flush=True
        )

        print(
            f"Elapsed: {time.time() - start:.1f} seconds",
            flush=True
        )


# --------------------------------------------------
# Save results
# --------------------------------------------------

results_df = pd.DataFrame(results)

predictions_df = pd.concat(
    all_predictions,
    ignore_index=True
)

results_df.to_csv(
    os.path.join(OUTPUT_DIR, "baseline_cv_results.csv"),
    index=False
)

predictions_df.to_csv(
    os.path.join(
        OUTPUT_DIR,
        "baseline_cv_genome_predictions.csv"
    ),
    index=False
)

print("\nFINAL RESULTS")
print(results_df.to_string(index=False))

print("\nBaseline experiment completed.", flush=True)
