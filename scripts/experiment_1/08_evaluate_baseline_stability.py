
#!/usr/bin/env python3

"""
Bootstrap uncertainty analysis for Experiment 1 baselines.

Uses out-of-fold genome-level predictions.
The held-out test set is not accessed.
"""

import os
import numpy as np
import pandas as pd

from sklearn.metrics import roc_auc_score, f1_score


# --------------------------------------------------
# Configuration
# --------------------------------------------------

ANALYSIS_DIR = "analysis/experiment_1"

N_BOOTSTRAPS = 2000
RANDOM_STATE = 42

FILES = {
    "kmer": "baseline_cv_genome_predictions.csv",
    "composition": "composition_cv_genome_predictions.csv",
}

CONFIGURATIONS = [
    ("6-mer", "Logistic Regression"),
    ("6-mer", "Linear SVM"),
    ("Composition", "Logistic Regression"),
    ("Composition", "Linear SVM"),
    ("Composition", "Random Forest"),
]


# --------------------------------------------------
# Load predictions
# --------------------------------------------------

def load_predictions():

    frames = []

    for filename in FILES.values():

        path = os.path.join(ANALYSIS_DIR, filename)

        if not os.path.isfile(path):
            raise FileNotFoundError(path)

        frames.append(pd.read_csv(path))

    df = pd.concat(frames, ignore_index=True)

    return df


# --------------------------------------------------
# Stratified bootstrap indices
# --------------------------------------------------

def stratified_bootstrap_indices(y, rng):

    positive = np.where(y == 1)[0]
    negative = np.where(y == 0)[0]

    sampled_positive = rng.choice(
        positive, size=len(positive), replace=True
    )

    sampled_negative = rng.choice(
        negative, size=len(negative), replace=True
    )

    return np.concatenate([
        sampled_positive,
        sampled_negative
    ])


# --------------------------------------------------
# Bootstrap confidence intervals
# --------------------------------------------------

def bootstrap_metrics(group, rng):

    y = group["label"].to_numpy(dtype=int)
    scores = group["score"].to_numpy(dtype=float)

    model_name = group["model"].iloc[0]

    threshold = (
        0.0 if model_name == "Linear SVM" else 0.5
    )

    auc_values = []
    f1_values = []

    for _ in range(N_BOOTSTRAPS):

        indices = stratified_bootstrap_indices(y, rng)

        y_sample = y[indices]
        score_sample = scores[indices]

        predictions = (
            score_sample >= threshold
        ).astype(int)

        auc_values.append(
            roc_auc_score(y_sample, score_sample)
        )

        f1_values.append(
            f1_score(
                y_sample,
                predictions,
                zero_division=0
            )
        )

    return {
        "roc_auc_mean": np.mean(auc_values),
        "roc_auc_lower": np.percentile(auc_values, 2.5),
        "roc_auc_upper": np.percentile(auc_values, 97.5),
        "f1_mean": np.mean(f1_values),
        "f1_lower": np.percentile(f1_values, 2.5),
        "f1_upper": np.percentile(f1_values, 97.5),
    }


# --------------------------------------------------
# Main analysis
# --------------------------------------------------

def main():

    rng = np.random.default_rng(RANDOM_STATE)

    df = load_predictions()

    results = []
    prediction_groups = {}

    for representation, model_name in CONFIGURATIONS:

        group = df[
            (df["representation"] == representation)
            & (df["model"] == model_name)
        ].copy()

        group = group.sort_values("sample_id")

        if len(group) != 80:
            raise ValueError(
                f"Expected 80 predictions for "
                f"{representation} / {model_name}; "
                f"found {len(group)}"
            )

        if group["sample_id"].duplicated().any():
            raise ValueError("Duplicate genome predictions.")

        if set(group["label"]) != {0, 1}:
            raise ValueError("Both classes must be present.")

        prediction_groups[
            (representation, model_name)
        ] = group

        metrics = bootstrap_metrics(group, rng)

        results.append({
            "representation": representation,
            "model": model_name,
            **metrics
        })

        print(
            f"{representation} / {model_name}: "
            f"AUC {metrics['roc_auc_mean']:.3f} "
            f"[{metrics['roc_auc_lower']:.3f}, "
            f"{metrics['roc_auc_upper']:.3f}]"
        )

    # --------------------------------------------------
    # Paired bootstrap comparison
    # --------------------------------------------------

    comparisons = [
        (
            ("6-mer", "Logistic Regression"),
            ("Composition", "Logistic Regression")
        ),
        (
            ("6-mer", "Logistic Regression"),
            ("Composition", "Linear SVM")
        ),
    ]

    differences = []

    for first_key, second_key in comparisons:

        first = prediction_groups[first_key]
        second = prediction_groups[second_key]

        first = first.set_index("sample_id").sort_index()
        second = second.set_index("sample_id").sort_index()

        if not first.index.equals(second.index):
            raise ValueError(
                "Paired predictions do not contain identical genomes."
            )

        y = first["label"].to_numpy(dtype=int)

        if not np.array_equal(
            y, second["label"].to_numpy(dtype=int)
        ):
            raise ValueError("Genome labels do not match.")

        first_scores = first["score"].to_numpy(dtype=float)
        second_scores = second["score"].to_numpy(dtype=float)

        delta_values = []

        for _ in range(N_BOOTSTRAPS):

            indices = stratified_bootstrap_indices(y, rng)

            delta = (
                roc_auc_score(
                    y[indices],
                    first_scores[indices]
                )
                -
                roc_auc_score(
                    y[indices],
                    second_scores[indices]
                )
            )

            delta_values.append(delta)

        differences.append({
            "comparison": (
                f"{first_key[0]} {first_key[1]} "
                f"vs {second_key[0]} {second_key[1]}"
            ),
            "auc_difference_mean": np.mean(delta_values),
            "lower_95": np.percentile(delta_values, 2.5),
            "upper_95": np.percentile(delta_values, 97.5),
            "bootstrap_fraction_positive": np.mean(
                np.array(delta_values) > 0
            )
        })

    # --------------------------------------------------
    # Save results
    # --------------------------------------------------

    results_df = pd.DataFrame(results)
    differences_df = pd.DataFrame(differences)

    results_df.to_csv(
        os.path.join(
            ANALYSIS_DIR,
            "baseline_bootstrap_confidence_intervals.csv"
        ),
        index=False
    )

    differences_df.to_csv(
        os.path.join(
            ANALYSIS_DIR,
            "baseline_paired_bootstrap_comparison.csv"
        ),
        index=False
    )

    print("\nPAIRED AUC DIFFERENCES")
    print(differences_df.to_string(index=False))

    print("\nBootstrap analysis completed.")


if __name__ == "__main__":
    main()
