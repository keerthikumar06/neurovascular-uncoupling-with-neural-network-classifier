%feature extraction for RS001 after registration QC has passed
%Run spm_startup and register_rs001_atlas first
%usethis table for analysis or model training

projectRoot = fileparts(mfilename('fullpath'));
workDir = fullfile(projectRoot, 'work', 'sub-RS001');
registrationDir = fullfile(workDir, 'registration');
dataRoot = fullfile(getenv('HOME'), 'ds005003');
subjectID = 'sub-RS001';
sessionID = 'ses-1';

boldFile = fullfile(registrationDir, ...
    'crsub-RS001_ses-1_task-rest_bold.nii');
atlasFile = fullfile(workDir, ...
    'epi_native_HarvardOxford-cort-maxprob-thr25-2mm.nii');
meanFile = fullfile(registrationDir, ...
    'meansub-RS001_ses-1_task-rest_bold.nii');
jsonFile = fullfile(dataRoot, subjectID, sessionID, 'func', ...
    'sub-RS001_ses-1_task-rest_bold.json');
labelFile = fullfile(projectRoot, 'results', 'subject_tumor_laterality.csv');
outFile = fullfile(projectRoot, 'results', 'roi_features_sub-RS001.csv');

requiredFiles = {boldFile, atlasFile, meanFile, jsonFile, labelFile};
for k = 1:numel(requiredFiles)
    if ~isfile(requiredFiles{k})
        error('Required input is missing: %s', requiredFiles{k});
    end
end
if ~exist('spm', 'file')
    error('Run spm_startup.m first so SPM is on the MATLAB path.');
end

% labeling values are max-probability index + 1 from the FSL XML.
roiNames = ["IFG_triangularis"; "IFG_opercularis"; "Precentral"; ...
    "STG_posterior"; "Postcentral"; "Intracalcarine"];
labelValues = [5; 6; 7; 10; 17; 24];
minVoxels = 10; %fixed threshold for this pilot
% record rather than hide failures

demographics = readtable(labelFile, 'TextType', 'string');
row = demographics(demographics.subject_id == subjectID, :);
if height(row) ~= 1 || ~ismember(row.tumor_side, ["left", "right"])
    error('Need exactly one unambiguous laterality label for %s.', subjectID);
end
tumorSide = row.tumor_side(1);

metadata = jsondecode(fileread(jsonFile));
TR = metadata.RepetitionTime;
fs = 1 / TR;

Vbold = spm_vol(boldFile);
Vatlas = spm_vol(atlasFile);
Vmean = spm_vol(meanFile);
if numel(Vbold) ~= 80
    error('Expected 80 volumes for RS001; found %d.', numel(Vbold));
end
[sameGrid, gridMessage] = spm_check_orientations(Vbold, false);
if ~sameGrid
    error(['BOLD volumes are not on one shared voxel grid. Run ' ...
        'register_rs001_atlas.m again. Details: %s'], gridMessage);
end
if ~isequal(Vbold(1).dim(1:3), Vatlas.dim(1:3)) || ...
        ~isequal(Vbold(1).dim(1:3), Vmean.dim(1:3))
    error('Atlas, mean EPI, and BOLD dimensions do not match.');
end

bold = spm_read_vols(Vbold);
atlasLabels = round(spm_read_vols(Vatlas));
meanEPI = spm_read_vols(Vmean);
if size(bold, 4) ~= numel(Vbold)
    error('Unexpected BOLD array size: %s', mat2str(size(bold)));
end

%split hemispheres by atlas voxel world coordinate and exclude voxels
%outside the measured mean EPI brain field
%the raw data remains unaltered
[xGrid, yGrid, zGrid] = ndgrid(1:Vatlas.dim(1), ...
    1:Vatlas.dim(2), 1:Vatlas.dim(3));
worldX = Vatlas.mat(1, 1) .* xGrid + Vatlas.mat(1, 2) .* yGrid + ...
    Vatlas.mat(1, 3) .* zGrid + Vatlas.mat(1, 4);
inBrain = isfinite(meanEPI) & meanEPI > 0;

nRows = numel(labelValues) * 2;
TR_seconds = repmat(TR, nRows, 1);
subject_id = strings(nRows, 1);
run_id = repmat("ses-1_task-rest", nRows, 1);
roi = strings(nRows, 1);
hemisphere = strings(nRows, 1);
tumor_side = repmat(tumorSide, nRows, 1);
label = nan(nRows, 1);
n_voxels = zeros(nRows, 1);
qc_status = strings(nRows, 1);
mean_raw_bold = nan(nRows, 1); %not a model input
mean_psc = nan(nRows, 1);
std_psc = nan(nRows, 1);
variance_psc = nan(nRows, 1);
skew_psc = nan(nRows, 1);
kurtosis_psc = nan(nRows, 1); %excess kurtosis
log_power_0_01_0_03 = nan(nRows, 1);
log_power_0_03_0_1 = nan(nRows, 1);

voxelSeries = reshape(bold, [], size(bold, 4));
rowIndex = 0;
for r = 1:numel(labelValues)
    for side = ["left", "right"]
        rowIndex = rowIndex + 1;
        subject_id(rowIndex) = subjectID;
        roi(rowIndex) = roiNames(r);
        hemisphere(rowIndex) = side;
        label(rowIndex) = double(side == tumorSide);

        if side == "right"
            sideMask = worldX > 0;
        else
            sideMask = worldX < 0;
        end
        roiMask = atlasLabels == labelValues(r) & sideMask & inBrain;
        n_voxels(rowIndex) = nnz(roiMask);
        if n_voxels(rowIndex) < minVoxels
            qc_status(rowIndex) = "insufficient_voxels";
            continue;
        end

        roiSeries = mean(voxelSeries(roiMask(:), :), 1, 'omitnan');
        baseline = mean(roiSeries, 'omitnan');
        if ~isfinite(baseline) || baseline <= 0 || any(~isfinite(roiSeries))
            qc_status(rowIndex) = "invalid_time_series";
            continue;
        end

        mean_raw_bold(rowIndex) = baseline;
        psc = 100 .* (roiSeries ./ baseline - 1);
        mean_psc(rowIndex) = mean(psc);
        x = detrend(psc(:), 1);
        mu = mean(x);
        centered = x - mu;
        sigma = sqrt(mean(centered .^ 2));
        if sigma <= eps
            qc_status(rowIndex) = "constant_time_series";
            continue;
        end
        z = centered ./ sigma;
        std_psc(rowIndex) = sigma;
        variance_psc(rowIndex) = sigma ^ 2;
        skew_psc(rowIndex) = mean(z .^ 3);
        kurtosis_psc(rowIndex) = mean(z .^ 4) - 3;

        %hann-windowed one-sided periodogram
        %zero-padding smooths the display grid
        %does not add frequency resolution to this scan.
        nTime = numel(x);
        nfft = 2 ^ nextpow2(nTime);
        win = 0.5 - 0.5 .* cos(2 .* pi .* (0:nTime-1)' ./ (nTime-1));
        X = fft(x .* win, nfft);
        Pxx = abs(X(1:nfft/2+1)) .^ 2 ./ (fs .* sum(win .^ 2));
        Pxx(2:end-1) = 2 .* Pxx(2:end-1);
        f = (0:nfft/2)' .* (fs / nfft);
        df = fs / nfft;
        band1 = f >= 0.01 & f < 0.03;
        band2 = f >= 0.03 & f <= 0.10;
        power1 = sum(Pxx(band1)) * df;
        power2 = sum(Pxx(band2)) * df;
        log_power_0_01_0_03(rowIndex) = log(power1 + eps);
        log_power_0_03_0_1(rowIndex) = log(power2 + eps);
        qc_status(rowIndex) = "ok";
    end
end

features = table(subject_id, run_id, roi, hemisphere, tumor_side, label, ...
    n_voxels, qc_status, TR_seconds, mean_raw_bold, mean_psc, std_psc, ...
    variance_psc, skew_psc, kurtosis_psc, log_power_0_01_0_03, ...
    log_power_0_03_0_1);
features.Properties.VariableNames{'log_power_0_01_0_03'} = ...
    'log_power_0.01_0.03';
features.Properties.VariableNames{'log_power_0_03_0_1'} = ...
    'log_power_0.03_0.1';
writetable(features, outFile);

disp(features(:, {'roi', 'hemisphere', 'label', 'n_voxels', 'qc_status'}));
fprintf('\nSaved pilot feature table to: %s\n', outFile);
fprintf(['Raw mean intensity is for description/QC only; it is not a model input. ' ...
    'The classifier should use PSC variability and spectral features.\n']);
