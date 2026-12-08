# Neurovascular ROI classifier

An exploratory, patient-grouped neural-network classifier for the question:
**Can resting-state BOLD features distinguish tumor-adjacent ROIs from a within-patient comparison ROI?**

## Important data limitation

OpenNeuro `ds005003` contains task and resting-state fMRI from brain-tumor patients. The files are BIDS organized. The published analysis using this dataset manually delineated tumor ROIs and mirrored them to the contralateral side; do not assume that validated voxel-level tumor masks are already provided. Confirm mask availability and labels with your advisor before training. Without ROI labels/masks, this model cannot be meaningfully trained.

## Analysis plan

1. Preprocess resting runs consistently (discard initial volumes, motion correction/regression, detrend, and use a prespecified band-pass such as 0.01–0.1 Hz). Record motion and QC exclusions.
2. Define a primary paired comparison: tumor ROI and its mirrored contralateral homologous ROI. Only add peritumoral distance bands if tumor masks can be drawn/reviewed reliably. Keep atlas ROIs secondary.
3. Average voxel time series within each ROI, then derive temporal features (mean, SD, variance, skew, kurtosis) and spectral features (Welch power in prespecified frequency bands). Avoid fitting features and ROIs after seeing test results.
4. Use a tiny MLP (one hidden layer) as the neural-network model. Compare against logistic regression and a majority/paired baseline. Given the small number of independent patients, the neural net is exploratory and may not outperform simpler models.
5. Split and validate by patient, never by ROI or run. Report grouped out-of-fold ROC-AUC, balanced accuracy, F1, and uncertainty across patient-level folds. Avoid claiming clinical utility.

## Feature table contract

`train_classifier.py` expects one row per ROI with columns:

- `subject_id`: patient identifier, only used for grouped cross-validation
- `label`: `1` tumor-adjacent / tumor-side, `0` reference / mirrored contralateral
- `mean`, `std`, `variance`, `skew`, `kurtosis`
- `log_power_0.01_0.03`, `log_power_0.03_0.1`

Keep paired ROIs linked by subject. If multiple runs or ROIs are rows, every row for a patient must remain in the same fold. No patient IDs, diagnoses, or labels can appear among features.

## Run

```bash
python train_classifier.py roi_features.csv --out results
```

Install dependencies with `pip install -r requirements.txt`.

## Resume-safe impact statement

Do not invent an accuracy claim. Once evaluated, report the number of patients/ROIs, patient-held-out balanced accuracy and ROC-AUC with uncertainty, and the exact comparison baseline. A strong portfolio contribution can be the reproducible preprocessing, ROI/QC workflow, leakage-safe evaluation, and honest limitations even if performance is modest.
# neurovascular-uncoupling-neural-network-classifier
