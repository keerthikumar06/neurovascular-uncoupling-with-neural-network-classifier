"""Patient-level classifier for broad tumor-location group from rs-fMRI ROIs.

Targets are frontal-involving versus temporal/parietal/occipital tumors.
Deep-only/insula-only location descriptions are excluded. Each patient is one
sample. Inputs are tumor-side minus contralateral differences, averaged across
that patient's QC-passed resting runs.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.metrics import (accuracy_score, balanced_accuracy_score,
                             f1_score, roc_auc_score)
from sklearn.model_selection import StratifiedGroupKFold, cross_val_predict
from sklearn.neural_network import MLPClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROIS = [
    "IFG_triangularis", "IFG_opercularis", "Precentral",
    "STG_posterior", "Postcentral", "Intracalcarine",
]
FEATURES = [
    "std_psc", "log_power_0.01_0.03", "log_power_0.03_0.1",
]
POSTERIOR_TERMS = ("temporal", "parietal", "occipital", "trigonal", "splenium")


def tumor_location_group(value: str) -> str | None:
    text = str(value).strip().lower()
    if "frontal" in text:
        return "frontal_involving"
    if any(term in text for term in POSTERIOR_TERMS):
        return "temporal_parietal_occipital"
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("features_csv", type=Path,
                        nargs="?", default=Path("results/roi_features_all.csv"))
    parser.add_argument("locations_csv", type=Path,
                        nargs="?", default=Path("results/subject_tumor_laterality.csv"))
    parser.add_argument("--out", type=Path,
                        default=Path("results/location_classifier"))
    args = parser.parse_args()

    features = pd.read_csv(args.features_csv,
                           dtype={"subject_id": str, "run_id": str})
    locations = pd.read_csv(args.locations_csv, dtype={"subject_id": str})
    required = {"subject_id", "roi", "label", "qc_status", *FEATURES}
    missing = required.difference(features.columns)
    if missing:
        raise SystemExit(f"Feature table missing columns: {sorted(missing)}")
    if locations.subject_id.duplicated().any():
        raise SystemExit("Tumor-location table has duplicate subject IDs")
    if "registration_qc" in features:
        features = features[features.registration_qc == "pass"].copy()
    features = features[features.qc_status == "ok"].copy()
    features["label"] = features.label.astype(int)
    features = features[features.roi.isin(ROIS)]

    locations["location_group"] = locations.tumor_location_text.map(tumor_location_group)
    eligible = locations[locations.location_group.notna()].copy()
    excluded = locations[locations.location_group.isna()][
        ["subject_id", "tumor_location_text"]
    ].copy()
    counts = eligible.location_group.value_counts().to_dict()
    if set(counts) != {"frontal_involving", "temporal_parietal_occipital"}:
        raise SystemExit(f"Unexpected location-group counts: {counts}")

    # Average repeat runs within participant, ROI, and tumor-relative side.
    means = features.groupby(["subject_id", "roi", "label"], as_index=False)[
        FEATURES
    ].mean()
    ids = sorted(set(means.subject_id).intersection(eligible.subject_id))
    X = pd.DataFrame(index=pd.Index(ids, name="subject_id"))
    for roi in ROIS:
        roi_rows = means[means.roi == roi]
        tumor = roi_rows[roi_rows.label == 1].set_index("subject_id")[FEATURES]
        contra = roi_rows[roi_rows.label == 0].set_index("subject_id")[FEATURES]
        delta = tumor.subtract(contra)
        delta.columns = [f"{roi}__tumor_minus_contra__{name}" for name in FEATURES]
        X = X.join(delta, how="left")

    labels = eligible.set_index("subject_id").location_group
    dataset = X.join(labels.rename("location_group"), how="inner").reset_index()
    dataset["target"] = (dataset.location_group == "frontal_involving").astype(int)
    if len(dataset) != len(eligible):
        missing_ids = sorted(set(eligible.subject_id) - set(dataset.subject_id))
        raise SystemExit(f"Missing feature rows for eligible patients: {missing_ids}")
    if dataset.target.value_counts().min() < 5:
        raise SystemExit(f"Too few patients per class: {counts}")

    args.out.mkdir(parents=True, exist_ok=True)
    dataset.to_csv(args.out / "patient_level_dataset.csv", index=False)
    excluded.to_csv(args.out / "excluded_locations.csv", index=False)

    feature_cols = [c for c in dataset.columns
                    if "__tumor_minus_contra__" in c]
    X_model = dataset[feature_cols]
    y = dataset.target.to_numpy()
    groups = dataset.subject_id.astype(str).to_numpy()
    cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=42)
    factories = {
        "logistic_regression": lambda: LogisticRegression(
            C=0.1, max_iter=2000, class_weight="balanced"),
        "neural_network": lambda: MLPClassifier(
            hidden_layer_sizes=(2,), activation="relu", alpha=5.0,
            max_iter=2000, random_state=42, early_stopping=False),
    }
    metric_rows = []
    prediction_rows = []
    # Constant, full-sample majority prediction gives a transparent reference
    # point; it is not fitted or tuned and its ROC-AUC is defined as 0.5.
    majority_label = int(np.bincount(y).argmax())
    baseline_predictions = np.full(len(y), majority_label, dtype=int)
    baseline_probabilities = np.full(len(y), 0.5, dtype=float)
    factories = {
        "majority_baseline": None,
        **factories,
    }
    for model_name, factory in factories.items():
        if factory is None:
            probabilities = baseline_probabilities
            predictions = baseline_predictions
        else:
            model = make_pipeline(SimpleImputer(strategy="median"),
                                  StandardScaler(), factory())
            probabilities = cross_val_predict(
                model, X_model, y, groups=groups, cv=cv,
                method="predict_proba")[:, 1]
            predictions = (probabilities >= 0.5).astype(int)
        metric_rows.append({
            "model": model_name,
            "patients": len(dataset),
            "frontal_involving": int((y == 1).sum()),
            "temporal_parietal_occipital": int((y == 0).sum()),
            "features": len(feature_cols),
            "accuracy": accuracy_score(y, predictions),
            "balanced_accuracy": balanced_accuracy_score(y, predictions),
            "f1": f1_score(y, predictions, zero_division=0),
            "roc_auc": roc_auc_score(y, probabilities),
            "cv": "5-fold stratified, patient-level",
            "warning": "Exploratory only; 29-patient sample, no external validation.",
        })
        prediction_rows.extend({
            "subject_id": sid,
            "true_location_group": group,
            "true_label": int(label),
            "model": model_name,
            "predicted_probability_frontal": float(prob),
            "predicted_label": int(pred),
        } for sid, group, label, prob, pred in zip(
            dataset.subject_id, dataset.location_group, y, probabilities, predictions
        ))

    # Nested patient-level CV for KNN: select k and voting rule using only each
    # outer training fold, then predict its held-out patients.
    knn_probabilities = np.full(len(y), np.nan)
    selected_ks = []
    outer_splits = list(cv.split(X_model, y, groups))
    for fold, (train_idx, test_idx) in enumerate(outer_splits):
        knn_pipe = make_pipeline(
            SimpleImputer(strategy="median"),
            StandardScaler(),
            KNeighborsClassifier(metric="minkowski", p=2),
        )
        inner_cv = StratifiedKFold(n_splits=3, shuffle=True,
                                   random_state=100 + fold)
        search = GridSearchCV(
            knn_pipe,
            param_grid={
                "kneighborsclassifier__n_neighbors": [3, 5, 7, 9],
                "kneighborsclassifier__weights": ["uniform", "distance"],
            },
            scoring="balanced_accuracy",
            cv=inner_cv,
            refit=True,
        )
        search.fit(X_model.iloc[train_idx], y[train_idx])
        knn_probabilities[test_idx] = search.best_estimator_.predict_proba(
            X_model.iloc[test_idx]
        )[:, list(search.best_estimator_.classes_).index(1)]
        selected_ks.append(search.best_params_[
            "kneighborsclassifier__n_neighbors"])
    knn_predictions = (knn_probabilities >= 0.5).astype(int)
    metric_rows.append({
        "model": "knn_nested_cv",
        "patients": len(dataset),
        "frontal_involving": int((y == 1).sum()),
        "temporal_parietal_occipital": int((y == 0).sum()),
        "features": len(feature_cols),
        "accuracy": accuracy_score(y, knn_predictions),
        "balanced_accuracy": balanced_accuracy_score(y, knn_predictions),
        "f1": f1_score(y, knn_predictions, zero_division=0),
        "roc_auc": roc_auc_score(y, knn_probabilities),
        "cv": "5-fold outer, 3-fold inner, patient-level",
        "selected_k_median": int(np.median(selected_ks)),
        "warning": "Exploratory only; 29-patient sample, no external validation.",
    })
    prediction_rows.extend({
        "subject_id": sid,
        "true_location_group": group,
        "true_label": int(label),
        "model": "knn_nested_cv",
        "predicted_probability_frontal": float(prob),
        "predicted_label": int(pred),
    } for sid, group, label, prob, pred in zip(
        dataset.subject_id, dataset.location_group, y,
        knn_probabilities, knn_predictions
    ))

    metrics = pd.DataFrame(metric_rows)
    metrics.to_csv(args.out / "metrics.csv", index=False)
    pd.DataFrame(prediction_rows).to_csv(
        args.out / "oof_predictions.csv", index=False)
    print(f"Eligible patients: {len(dataset)}; excluded: {len(excluded)}")
    print(f"Class counts: {counts}")
    print(metrics.to_string(index=False))
    print(f"Saved patient-level data and model outputs in {args.out}")


if __name__ == "__main__":
    main()
