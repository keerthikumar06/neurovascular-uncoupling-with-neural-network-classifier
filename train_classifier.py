"""Patient-grouped ROI classifier for ds005003 feature tables.

Input CSV: one row per ROI (or paired ROI summary), with subject_id, label
(0=reference, 1=tumor-adjacent), and numeric feature columns listed below.
The patient ID is used only to split groups, never as a model feature.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.metrics import (accuracy_score, balanced_accuracy_score,
                             f1_score, roc_auc_score)
from sklearn.model_selection import StratifiedGroupKFold, cross_val_predict
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

FEATURES = [
    "mean", "std", "variance", "skew", "kurtosis",
    "log_power_0.01_0.03", "log_power_0.03_0.1",
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("features_csv", type=Path)
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()

    df = pd.read_csv(args.features_csv)
    required = {"subject_id", "label", *FEATURES}
    missing = required.difference(df.columns)
    if missing:
        raise SystemExit(f"Missing columns: {', '.join(sorted(missing))}")
    df = df.dropna(subset=["subject_id", "label"]).copy()
    df["label"] = df["label"].astype(int)
    if set(df.label.unique()) != {0, 1}:
        raise SystemExit("label must contain both 0 (reference) and 1 (tumor-adjacent)")

    # Stratified grouped CV prevents ROIs/runs from one patient entering both sides.
    groups = df.subject_id.astype(str).to_numpy()
    y = df.label.to_numpy()
    n_groups = len(np.unique(groups))
    n_splits = min(5, n_groups)
    if n_splits < 3:
        raise SystemExit("Need at least 3 distinct patients for grouped CV")
    cv = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=42)
    model = make_pipeline(
        SimpleImputer(strategy="median"),
        StandardScaler(),
        MLPClassifier(hidden_layer_sizes=(8,), activation="relu",
                      alpha=1.0, early_stopping=False, max_iter=1500,
                      random_state=42),
    )
    prob = cross_val_predict(model, df[FEATURES], y, groups=groups,
                             cv=cv, method="predict_proba")[:, 1]
    pred = (prob >= 0.5).astype(int)
    try:
        auc = roc_auc_score(y, prob)
    except ValueError:
        auc = float("nan")
    metrics = pd.DataFrame([{
        "patients": n_groups,
        "rois": len(df),
        "accuracy": accuracy_score(y, pred),
        "balanced_accuracy": balanced_accuracy_score(y, pred),
        "f1": f1_score(y, pred, zero_division=0),
        "roc_auc": auc,
        "warning": "Exploratory only; report patient-level uncertainty and compare to simple baselines.",
    }])
    args.out.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(args.out / "metrics.csv", index=False)
    pd.DataFrame({"subject_id": groups, "true_label": y,
                  "predicted_probability": prob, "predicted_label": pred
                  }).to_csv(args.out / "oof_predictions.csv", index=False)
    print(metrics.to_string(index=False))
    print(f"Saved metrics and out-of-fold predictions in {args.out}")


if __name__ == "__main__":
    main()
