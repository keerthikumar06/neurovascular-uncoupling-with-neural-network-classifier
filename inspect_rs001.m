%% Inspect the RS001 resting-state fMRI scan
% First-pass data check only. This does NOT perform motion correction,
% anatomical registration, brain masking, or validated ROI extraction.

clear; close all; clc;

% The dataset is in your Mac home folder: /Users/<username>/ds005003
homeDir = getenv('HOME');
boldFile = fullfile(homeDir, 'ds005003', 'sub-RS001', 'ses-1', 'func', ...
    'sub-RS001_ses-1_task-rest_bold.nii.gz');
jsonFile = fullfile(homeDir, 'ds005003', 'sub-RS001', 'ses-1', 'func', ...
    'sub-RS001_ses-1_task-rest_bold.json');

if ~isfile(boldFile)
    error('Cannot find resting-state file: %s', boldFile);
end
if ~isfile(jsonFile)
    error('Cannot find metadata JSON: %s', jsonFile);
end

% Read acquisition metadata and the 4D volume (X, Y, Z, time).
info = niftiinfo(boldFile);
meta = jsondecode(fileread(jsonFile));
bold = double(niftiread(boldFile));
arraySize = size(bold);

if numel(arraySize) < 4
    error('Expected a 4D fMRI image, but got an array with size %s.', ...
        mat2str(arraySize));
end

nVolumes = arraySize(4);
TR = meta.RepetitionTime;  % seconds per volume, from BIDS sidecar
fs = 1 / TR;               % sampling rate in Hz
nyquistHz = fs / 2;
durationSec = (nVolumes - 1) * TR;

fprintf('File: %s\n', boldFile);
fprintf('Array size [X Y Z T]: %s\n', mat2str(arraySize));
fprintf('TR: %.4f seconds | Sampling rate: %.4f Hz | Nyquist: %.4f Hz\n', ...
    TR, fs, nyquistHz);
fprintf('Volumes: %d | Approximate sampled duration: %.1f seconds (%.2f min)\n', ...
    nVolumes, durationSec, durationSec / 60);
fprintf('Voxel dimensions from NIfTI header: %s\n', ...
    mat2str(info.PixelDimensions));

% Plot a mean EPI slice to check that the image loaded and has signal.
meanEPI = mean(bold, 4, 'omitnan');
middleSlice = ceil(size(meanEPI, 3) / 2);

figure('Name', 'RS001 resting scan: mean EPI');
imagesc(meanEPI(:, :, middleSlice)');
axis image; set(gca, 'YDir', 'normal'); colorbar;
title(sprintf('Mean EPI, middle slice (slice index %d)', middleSlice));
xlabel('Voxel index'); ylabel('Voxel index');

% Plot a center voxel only as a loading/sanity check. Its anatomical location
% must be checked in an image viewer before interpreting its signal.
voxel = ceil(arraySize(1:3) / 2);
voxelSignal = squeeze(bold(voxel(1), voxel(2), voxel(3), :));
timeSec = (0:nVolumes - 1)' * TR;

figure('Name', 'RS001 center-voxel sanity check');
plot(timeSec, voxelSignal, 'LineWidth', 1);
grid on;
title(sprintf('Unprocessed signal at voxel [%d %d %d]', voxel));
xlabel('Time (seconds)'); ylabel('NIfTI intensity (arbitrary units)');

fprintf('\nNext: check that the mean EPI image looks brain-shaped and that the\n');
fprintf('center-voxel trace is not all zeros. This is raw data, not yet motion-\n');
fprintf('corrected or ROI-registered. Do not use this voxel as a tumor label.\n');
