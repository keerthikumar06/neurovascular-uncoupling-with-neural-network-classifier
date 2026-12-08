# Resting-State BOLD Features Near Brain Tumors

An exploratory digital signal processing (DSP) and machine-learning project using the OpenNeuro `ds005003` retrospective task/rest fMRI dataset.

## Why this question

fMRI does not directly measure neurons firing. It measures changes in blood oxygenation over time (the BOLD signal), which are related to neural activity through changes in blood flow and oxygen use. NVU is a disruption in that relationship: activity may occur, but the local blood-flow response may be weakened, delayed, or otherwise altered. Tumors can also change vessels, tissue, and signal quality, so BOLD differences have more than one possible explanation.

The project asks whether a small, fixed set of temporal and frequency features can distinguish a prespecified tumor-side ROI from its within-patient comparison. The model can detect statistical patterns; it cannot identify the biological cause of those patterns.

## Dataset

`ds005003` contains retrospective task-based and resting-state fMRI from patients with brain tumors, organized in BIDS. The dataset repository lists 42 participant folders and includes anatomical and functional MRI data; the exact usable sample depends on file completeness and quality checks. A published analysis of this dataset retained 29 glioma cases after exclusions and manually delineated tumor ROIs before mirroring them to the contralateral side. 

Dataset: [OpenNeuro ds005003](https://openneuro.org/datasets/ds005003) · [dataset repository](https://github.com/OpenNeuroDatasets/ds005003)

## ROI plan: 


## Analysis workflow

1. **Inventory and QC:** List subjects, runs, TR, number of volumes, missing files, and tumor-side information. Check the 4D shape and NIfTI metadata for RS001 before scaling up.
2. **Preprocess consistently:** Discard initial volumes if justified, correct motion using a neuroimaging preprocessing tool, remove trends, and model motion nuisance effects. Record QC metrics and exclusion rules. Do not describe filtering as motion correction.
3. **Define ROIs before looking at outcomes:** Pick the primary ROI set and paired comparison rule. Confirm atlas-to-subject-to-functional registration on overlays. Use tumor-distance rings only if a reliable tumor mask exists.
4. **Extract regional signals:** Average voxel time series within each ROI, per run. Avoid using one whole-brain average as the main feature: it mixes distinct regions and can hide local differences. Retain whole-brain signal only as a clearly labeled QC/reference measure.
5. **Filter and extract fixed features:** For each ROI/run, compute mean, standard deviation, variance, skewness, kurtosis, and prespecified spectral power features. If signals are z-scored or demeaned, explain why the raw mean is no longer meaningful. Treat runs from the same person as repeated measures, not independent people.
6. **Compare paired ROIs:** First plot subject-level paired differences and summarize effect sizes. This makes the analysis interpretable before machine learning.
7. **Train the approved neural network:** Use a small multilayer perceptron (one hidden layer) because the cohort is small. Compare it with logistic regression and a majority-class baseline. All ROIs and runs from one person must stay in the same cross-validation fold. Fit imputation/scaling only inside each training fold.
8. **Report honestly:** Give the number of usable patients and ROIs, grouped out-of-fold balanced accuracy, ROC-AUC and F1 (where class balance allows), plus uncertainty across folds. Do not split individual ROIs randomly across train/test. Do not claim clinical performance.

## Feature table for the starter classifier

[`train_classifier.py`](train_classifier.py) currently expects one row per ROI with these columns:

| Column | Meaning |
|---|---|
| `subject_id` | Patient grouping key; never a model input |
| `label` | `1` tumor-adjacent (or tumor-side if using the fallback), `0` contralateral comparison |
| `mean`, `std`, `variance`, `skew`, `kurtosis` | Temporal features from the regional time series |
| `log_power_0.01_0.03`, `log_power_0.03_0.1` | Example prespecified band-power features; confirm frequency bands against sampling and analysis plan |

## Classifier use



## References

- Park et al. (2020), [Mapping Language Function With Task-Based vs. Resting-State Functional MRI](https://doi.org/10.1371/journal.pone.0236423).
- Dierker et al. (2017), [Resting-State Functional Magnetic Resonance Imaging in Presurgical Functional Mapping: Sensorimotor Localization](https://doi.org/10.1016/j.nic.2017.06.011).
- [OpenNeuro ds005003 dataset description](https://github.com/OpenNeuroDatasets/ds005003/blob/main/dataset_description.json).
- [Characterizing Hemodynamic Alterations in Glioma: Insights From Resting-State Functional MRI (2025)](https://doi.org/10.1111/jon.70082).

Data acknowledgement: “Data was sourced from the OpenNeuro database, accession number ds005003.” See the dataset description for citation details and licensing.
