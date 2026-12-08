# Resting-State BOLD Features Near Brain Tumors

An exploratory digital signal processing (DSP) and machine-learning project using the OpenNeuro `ds005003` retrospective task/rest fMRI dataset.

> **Project question:** Do prespecified resting-state BOLD signal features differ between tumor-side regions and paired contralateral homologous regions in patients with brain tumors?
>
> **Interpretation limit:** A difference in BOLD signal features is compatible with altered hemodynamics, but resting-state BOLD alone does not prove neurovascular uncoupling (NVU). This project is not a diagnostic tool.

## Why this question

fMRI does not directly measure neurons firing. It measures changes in blood oxygenation over time (the BOLD signal), which are related to neural activity through changes in blood flow and oxygen use. NVU is a disruption in that relationship: activity may occur, but the local blood-flow response may be weakened, delayed, or otherwise altered. Tumors can also change vessels, tissue, and signal quality, so BOLD differences have more than one possible explanation.

The project asks whether a small, fixed set of temporal and frequency features can distinguish a prespecified tumor-side ROI from its within-patient comparison. The model can detect statistical patterns; it cannot identify the biological cause of those patterns.

## Dataset

`ds005003` contains retrospective task-based and resting-state fMRI from patients with brain tumors, organized in BIDS. The dataset repository lists 42 participant folders and includes anatomical and functional MRI data; the exact usable sample depends on file completeness and quality checks. A published analysis of this dataset retained 29 glioma cases after exclusions and manually delineated tumor ROIs before mirroring them to the contralateral side. Do not assume expert-reviewed tumor masks are included in the public files; verify the files and ROI-labeling plan before modeling.

Dataset: [OpenNeuro ds005003](https://openneuro.org/datasets/ds005003) · [dataset repository](https://github.com/OpenNeuroDatasets/ds005003)

## ROI plan: choose a label you can defend

An anatomical atlas defines named brain regions. By itself it does **not** say which voxels are tumor-adjacent. Keep these two questions separate:

1. **Preferred, if tumor masks can be obtained or reviewed:** Compare an ROI defined from the tumor mask (or a prespecified distance band around it) with its mirrored contralateral homologous ROI. Call the positive class `tumor-adjacent` only if the ROI rule actually defines adjacency.
2. **Fallback, feasible with atlas ROIs and tumor laterality/location:** Compare predefined tumor-side atlas ROIs with their contralateral homologues. Label this `tumor-side` versus `contralateral`, **not** `tumor-adjacent`. A region on the tumor side may be far from the lesion.

Use a small set of primary ROIs. Motor, language, visual, and somatosensory regions are reasonable atlas candidates only when the tumor location and ROI overlap make the comparison meaningful. Keep the rest exploratory. Register the atlas to each subject's anatomy, then into functional space, and visually inspect overlays; tumors can distort anatomy and registration.

## DSP concepts demonstrated

These three are the strongest class concepts because each has a distinct role in the analysis:

1. **Fourier analysis (DFT/FFT and PSD):** Convert each ROI time series into frequency content. Estimate power in fixed low-frequency bands; PSD is more interpretable than raw FFT magnitude for comparing signal power.
2. **Digital filtering / filter design (FIR or IIR):** Detrend and apply a documented temporal band-pass for the prespecified analysis. Show the frequency response and explain cutoff and edge-effect choices. Filtering cannot remove motion artifacts by itself.
3. **Image processing:** Load 4D NIfTI data, map atlas/ROI masks into functional-image space, apply masks, and average the selected voxel time series. Verify spatial orientation, voxel dimensions, and mask alignment before extracting signals.

**Time-frequency analysis** (spectrogram/STFT) is a strong optional extension and connects to the course's time-frequency unit. It is not an independent substitute for all three concepts above. Your existing FFT, PSD, and spectrogram work on RS001 is a useful single-subject prototype, not a classifier dataset.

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

Before training, the MATLAB/Python extraction workflow still needs to produce this table and document its preprocessing. Do not pool runs or multiply ROI rows and then describe them as independent patients.

## Classifier use

Install the Python dependencies with `pip install -r requirements.txt`, then run:

```bash
python train_classifier.py roi_features.csv --out results
```

The script writes grouped out-of-fold predictions and summary metrics. Its output is only meaningful once valid ROI labels and features exist. With one subject (RS001), you can validate the signal-processing and visualization pipeline, but you cannot estimate generalization or train a meaningful patient-level classifier.

## Scope to finish a course project

Keep the deliverable focused: (1) reproducible DSP processing for a set of usable subjects, (2) a documented and visually checked paired ROI definition, (3) subject-level paired feature plots/statistics, and (4) the neural-network-versus-baseline comparison if there are enough labeled patients. If masks/registration or usable sample size block the classifier, report that constraint and present the single-subject pipeline as a pilot; do not quietly substitute an invalid label.

## Potential project impact

Quantify completed work rather than promising an accuracy result: number of subjects/runs processed, number of paired ROIs extracted, share of runs passing QC, reproducibility of feature extraction, and patient-held-out model performance with uncertainty. A reliable pipeline and leakage-safe evaluation are valuable outcomes even when the classifier is modest.

## References

- Park et al. (2020), [Mapping Language Function With Task-Based vs. Resting-State Functional MRI](https://doi.org/10.1371/journal.pone.0236423).
- Dierker et al. (2017), [Resting-State Functional Magnetic Resonance Imaging in Presurgical Functional Mapping: Sensorimotor Localization](https://doi.org/10.1016/j.nic.2017.06.011).
- [OpenNeuro ds005003 dataset description](https://github.com/OpenNeuroDatasets/ds005003/blob/main/dataset_description.json).
- [Characterizing Hemodynamic Alterations in Glioma: Insights From Resting-State Functional MRI (2025)](https://doi.org/10.1111/jon.70082).

Data acknowledgement: “Data was sourced from the OpenNeuro database, accession number ds005003.” See the dataset description for citation details and licensing.
