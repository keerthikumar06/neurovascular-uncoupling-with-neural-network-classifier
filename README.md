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
