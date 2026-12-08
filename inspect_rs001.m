%%inspect the RS001 resting state scan

clear; close all; clc;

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

%read acquisition metadata and 4D volume (X, Y, Z, time).
info = niftiinfo(boldFile);
meta = jsondecode(fileread(jsonFile));
bold = double(niftiread(boldFile));
arraySize = size(bold);

if numel(arraySize) < 4
    error('Expected a 4D fMRI image, but got an array with size %s.', ...
        mat2str(arraySize));
end

nVolumes = arraySize(4);
TR = meta.RepetitionTime;  %seconds per volume, from brain imaging data structure (BIDS) sidecar
fs = 1 / TR;               %sampling rate in Hz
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

%mean EPI slice plot 
%check that the image loaded and has signal.
meanEPI = mean(bold, 4, 'omitnan');
middleSlice = ceil(size(meanEPI, 3) / 2);

figure('Name', 'RS001 resting scan: mean EPI');
imagesc(meanEPI(:, :, middleSlice)');
axis image; set(gca, 'YDir', 'normal'); colorbar;
title(sprintf('Mean EPI, middle slice (slice index %d)', middleSlice));
xlabel('Voxel index'); ylabel('Voxel index');

%plot a center voxel to check anatomical location
voxel = ceil(arraySize(1:3) / 2);
voxelSignal = squeeze(bold(voxel(1), voxel(2), voxel(3), :));
timeSec = (0:nVolumes - 1)' * TR;

figure('Name', 'RS001 center-voxel sanity check');
plot(timeSec, voxelSignal, 'LineWidth', 1);
grid on;
title(sprintf('Unprocessed signal at voxel [%d %d %d]', voxel));
xlabel('Time (seconds)'); ylabel('NIfTI intensity');
