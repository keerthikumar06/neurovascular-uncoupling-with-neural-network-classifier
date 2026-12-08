"""Patient-grouped ROI classifier for ds005003 feature tables.

Input CSV: one row per ROI hemisphere, with subject_id, roi, label
(0=contralateral, 1=tumor-side), and numeric feature columns listed below.
Models are evaluated separately per parcel. The patient ID is used only to
split groups, never as a model feature. Absolute mean BOLD intensity is
excluded because it depends strongly on scanner scaling and receive-field bias.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (accuracy_score, balanced_accuracy_score,
                             f1_score, roc_auc_score)
from sklearn.model_selection import StratifiedGroupKFold, cross_val_predict
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

FEATURES = [
    "std_psc", "variance_psc", "skew_psc", "kurtosis_psc",
    "log_power_0.01_0.03", "log_power_0.03_0.1",
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("features_csv", type=Path)
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()

    df = pd.read_csv(args.features_csv)
    required = {"subject_id", "roi", "label", *FEATURES}
    missing = required.difference(df.columns)
    if missing:
        raise SystemExit(f"Missing columns: {', '.join(sorted(missing))}")
    df = df.dropna(subset=["subject_id", "roi", "label"]).copy()
    if "qc_status" in df.columns:
        df = df[df.qc_status == "ok"].copy()
    if "registration_qc" in df.columns:
        df = df[df.registration_qc == "pass"].copy()
        if df.empty:
            raise SystemExit(
                "No rows have passed registration QC. Review overlays and "
                "apply qc_review_manifest.csv first."
            )
    df["label"] = df["label"].astype(int)
    if set(df.label.unique()) != {0, 1}:
        raise SystemExit("label must contain both 0 (contralateral) and 1 (tumor-side)")

    model_factories = {
        "logistic_regression": lambda: LogisticRegression(C=1.0, max_iter=2000),
        "neural_network": lambda: MLPClassifier(
            hidden_layer_sizes=(4,), activation="relu", alpha=1.0,
            early_stopping=False, max_iter=1500, random_state=42),
    }
    metric_rows = []
    prediction_frames = []
    # Separate models avoid mixing anatomical parcels with different baselines.
    for roi_name, roi_df in df.groupby("roi", sort=True):
        groups = roi_df.subject_id.astype(str).to_numpy()
        y = roi_df.label.to_numpy()
        n_groups = len(np.unique(groups))
        n_splits = min(5, n_groups)
        if n_splits < 3:
            print(f"Skipping {roi_name}: fewer than 3 patients")
            continue
        cv = StratifiedGroupKFold(n_splits=n_splits, shuffle=True,
                                  random_state=42)
        for model_name, factory in model_factories.items():
            model = make_pipeline(
                SimpleImputer(strategy="median"),
                StandardScaler(),
                factory(),
            )
            prob = cross_val_predict(model, roi_df[FEATURES], y,
                                     groups=groups, cv=cv,
                                     method="predict_proba")[:, 1]
            pred = (prob >= 0.5).astype(int)
            try:
                auc = roc_auc_score(y, prob)
            except ValueError:
                auc = float("nan")
            metric_rows.append({
                "roi": roi_name,
                "model": model_name,
                "patients": n_groups,
                "paired_rows": len(roi_df),
                "accuracy": accuracy_score(y, pred),
                "balanced_accuracy": balanced_accuracy_score(y, pred),
                "f1": f1_score(y, pred, zero_division=0),
                "roc_auc": auc,
                "warning": "Exploratory only; patient is the independent unit.",
            })
            prediction_frames.append(pd.DataFrame({
                "subject_id": groups,
                "roi": roi_name,
                "model": model_name,
                "true_label": y,
                "predicted_probability": prob,
                "predicted_label": pred,
            }))
    if not metric_rows:
        raise SystemExit("No ROI had enough patient groups for grouped CV")
    metrics = pd.DataFrame(metric_rows)
    args.out.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(args.out / "metrics.csv", index=False)
    pd.concat(prediction_frames, ignore_index=True).to_csv(
        args.out / "oof_predictions.csv", index=False)
    print(metrics.to_string(index=False))
    print(f"Saved metrics and out-of-fold predictions in {args.out}")


if __name__ == "__main__":
    main()
