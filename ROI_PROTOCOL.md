# ROI definition protocol

## Decision

The local copy contains 32 subjects with matching entries in `patient_demographics.csv` and a T1-weighted scan for each. I found no obvious tumor segmentation files by filename; 15 of the 32 local subjects do not have a T2-weighted scan. Therefore, reviewed lesion masks are not currently ready to use. Use the atlas fallback unless an advisor/neuroimaging collaborator can provide or review tumor masks.

## Recommended fallback: tumor-side vs contralateral homologous atlas ROI

### Research question

**Do prespecified resting-state BOLD temporal and spectral features differ between Harvard-Oxford atlas ROIs in the tumor hemisphere and their mirrored contralateral homologues?**

Call the classes `tumor-side` and `contralateral`. Do not call them `tumor-adjacent` or `healthy`; without a lesion mask, the analysis does not establish distance to the tumor or that the other hemisphere is unaffected.

### ROI definitions

Use the Harvard-Oxford Cortical Structural Atlas, with the same atlas version, probability/label threshold, and processing rules for every subject and both hemispheres.

| Functional system | Harvard-Oxford parcel(s) | Interpretation |
|---|---|---|
| Motor | Precentral Gyrus | Anatomical motor-region proxy |
| Somatosensory | Postcentral Gyrus | Anatomical somatosensory-region proxy |
| Visual | Intracalcarine Cortex | Visual-region proxy; not the entire visual system |
| Language, frontal | Inferior Frontal Gyrus, pars opercularis and pars triangularis | Frontal language-related proxies; keep parcels separate initially |
| Language, temporal | Superior Temporal Gyrus, posterior division | Posterior temporal language-related proxy |

These are atlas-defined anatomical parcels, not complete functional networks. Keep all listed parcels fixed across participants. The tumor location text can describe the sample and support exploratory subgroup plots; it is too coarse to convert reliably into a peritumoral ROI. Language parcels are lateralized in many people, so their paired results need a separate, cautious interpretation.

### Labels

For each participant and parcel, use the tumor laterality from the demographics table to label the corresponding hemisphere `tumor-side` (1) and the same parcel in the opposite hemisphere `contralateral` (0). All 32 local subject IDs match the demographics table and have a nonblank tumor-location entry. The source typo `Rght` for RS001 should normalize to `right`, giving 25 left-sided and 7 right-sided cases. Do not infer left/right from the task name or from a signal plot. Exclude bilateral, midline, or unclear laterality from the primary paired comparison unless an advisor defines a consistent rule in advance.

### Spatial steps and quality control

1. Start with each subject's anatomical T1 image and the atlas in standard space.
2. Register the T1 image to standard space and the functional image to the T1 image using a documented neuroimaging registration workflow.
3. Transform each atlas parcel into the subject's functional space using nearest-neighbor interpolation for discrete labels, or a fixed probability threshold for probabilistic masks.
4. Visually inspect overlays on anatomical and functional images for every participant. Record `pass/fail` and reason before feature extraction. Tumors can distort anatomy and registration.
5. Require at least 10 in-brain EPI voxels per ROI. Apply the same rule to both hemispheres, runs, and participants; record counts and flag smaller masks rather than silently treating them as valid.
6. Extract each ROI's mean voxel time series for each resting run. Keep the two homologous ROIs and all runs from a participant linked by subject ID.

### Statistical and machine-learning unit

The local inventory has 32 people and 61 valid resting runs (one extra sidecar has no matching NIfTI). People are the independent units; runs and ROI parcels are repeated observations. First report paired tumor-side-minus-contralateral feature differences separately for each parcel. For an exploratory classifier, either fit a model per parcel or include parcel identity as a categorical input. Keep every row from one person in the same validation fold. Report the strong tumor-side imbalance (25 left, 7 right); treat laterality subgroup analysis as a sensitivity check because the right-sided subgroup is small. Do not include the tumor-side label or the laterality rule itself among model inputs. Compare the approved small neural network with logistic regression.

Because the cohort is small, present model performance as exploratory and report patient-grouped out-of-fold metrics with uncertainty. Do not interpret successful hemisphere classification as proof of neurovascular uncoupling.

## Optional mask-based extension

If an advisor or qualified collaborator can supply/review masks, define a lesion mask in anatomical space from the available structural images (ideally with appropriate T2/FLAIR contrast). Review each mask, transform it to functional space, and define peritumoral distance bands in millimeters from the mask boundary. Compare those bands with a mirrored homologous control. This supports a tumor-adjacent label only if the boundary and distance rule are actually validated. The current dataset folder does not appear to include these annotations, and the missing T2 scans make a uniform T2-based manual protocol unavailable for all subjects.

## Sign-off question for the advisor

> We have 32 local participants with resting-state scans and tumor laterality/location in the demographics file, but no obvious reviewed tumor masks. Is it acceptable to define fixed bilateral Harvard-Oxford anatomical parcels, label them tumor-side versus contralateral homologous based on tumor laterality, and describe the result as a hemispheric BOLD-feature comparison rather than tumor-adjacent classification? If tumor-adjacent is essential, can you provide/review lesion masks and advise how to handle participants without T2 scans?

## Atlas reference

The Harvard-Oxford cortical and subcortical atlases are distributed with FSL as probabilistic structural atlases. Their parcels are anatomical labels; they do not establish tumor distance or functional activation.

- [FSL standard templates and atlases](https://fsl.fmrib.ox.ac.uk/fsl/docs/other/datasets.html)
- [Harvard-Oxford atlas XML format and probability-map description](https://fsl.fmrib.ox.ac.uk/fsl/docs/other/atlas_xml.html)
