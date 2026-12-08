# Resting-State BOLD Features Near Brain Tumors

An exploratory digital signal processing (DSP) and machine-learning project using the OpenNeuro `ds005003` retrospective task/rest fMRI dataset.

## Purpose

fMRI does not directly measure neurons firing. It measures changes in blood oxygenation over time (the BOLD signal), which are related to neural activity through changes in blood flow and oxygen use. NVU is a disruption in that relationship: activity may occur, but the local blood-flow response may be weakened, delayed, or otherwise altered. Tumors can also change vessels, tissue, and signal quality, so BOLD differences have more than one possible explanation.

The classifier tests whether temporal and frequency features can distinguish a prespecified atlas ROI in the tumor hemisphere from its homologous contralateral ROI. Without reviewed lesion masks, these are **tumor-side** and **contralateral** labels, not tumor-adjacent and healthy labels.

## Dataset

`ds005003` contains retrospective task-based and resting-state fMRI from patients with brain tumors, organized in BIDS. The dataset repository lists 42 participant folders and includes anatomical and functional MRI data; the exact usable sample depends on file completeness and quality checks. A published analysis of this dataset retained 29 glioma cases after exclusions and manually delineated tumor ROIs before mirroring them to the contralateral side. 

Dataset: [OpenNeuro ds005003](https://openneuro.org/datasets/ds005003) · [dataset repository](https://github.com/OpenNeuroDatasets/ds005003)

## ROI plan

Use fixed Harvard-Oxford cortical parcels: Precentral Gyrus (motor), Postcentral Gyrus (somatosensory), Intracalcarine Cortex (visual), Inferior Frontal Gyrus pars opercularis and pars triangularis, and posterior Superior Temporal Gyrus (language-related anatomical proxies). Each subject's tumor side comes from the demographics table; the same parcel in the opposite hemisphere is the paired comparison. See [`ROI_PROTOCOL.md`](ROI_PROTOCOL.md) for label rules and quality control.

There are 32 locally mapped subjects (25 left-sided, 7 right-sided). Treat this as a small exploratory cohort. Keep both hemispheres and all runs from one participant in a single validation fold; compare the neural network against logistic regression. Do not use subject ID or the label rule as model inputs.


## Analysis workflow

1. Check local subject files and laterality labels (`inventory_rest_scans.m`, `create_subject_labels.m`).
2. Motion-correct each resting run, register the standard-space atlas through each subject's anatomy, and align it to that subject's BOLD reference. Visually check overlays before extracting any signals.
3. Extract the mean ROI BOLD series and calculate predeclared temporal and spectral features.
4. Make paired tumor-side/contralateral feature comparisons.
5. Train and evaluate patient-grouped models, reporting uncertainty and the small, imbalanced sample.

In MATLAB, set the Current Folder to this project and run `spm_startup`, `prepare_rs001_inputs`, and `inspect_registration_inputs`. Then run `realign_rs001` to motion-correct the first resting run and create a motion plot. Next, `register_rs001_atlas` segments the T1, maps the atlas into native anatomy, aligns the EPI, and opens a candidate-ROI overlay for manual review. These scripts use working copies under the ignored `work/` folder, leaving the source dataset unchanged. The Harvard-Oxford atlas is distributed by FSL; local atlas files and working images are excluded from Git.

## Feature table for the starter classifier

[`train_classifier.py`](train_classifier.py) currently expects one row per ROI with these columns:

| Column | Meaning |
|---|---|
| `subject_id` | Patient grouping key; never a model input |
| `label` | `1` tumor-side, `0` contralateral |
| `mean`, `std`, `variance`, `skew`, `kurtosis` | Temporal features from the regional time series |
| `log_power_0.01_0.03`, `log_power_0.03_0.1` | Example prespecified band-power features; confirm frequency bands against sampling and analysis plan |

## Classifier use



## References

- Park et al. (2020), [Mapping Language Function With Task-Based vs. Resting-State Functional MRI](https://doi.org/10.1371/journal.pone.0236423).
- Dierker et al. (2017), [Resting-State Functional Magnetic Resonance Imaging in Presurgical Functional Mapping: Sensorimotor Localization](https://doi.org/10.1016/j.nic.2017.06.011).
- [OpenNeuro ds005003 dataset description](https://github.com/OpenNeuroDatasets/ds005003/blob/main/dataset_description.json).
- [Characterizing Hemodynamic Alterations in Glioma: Insights From Resting-State Functional MRI (2025)](https://doi.org/10.1111/jon.70082).

Data acknowledgement: “Data was sourced from the OpenNeuro database, accession number ds005003.” See the dataset description for citation details and licensing.
