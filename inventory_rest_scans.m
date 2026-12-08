%% Inventory all resting-state scans in ds005003
%reads BIDS JSON and NIfTI headers only

clear; clc;

homeDir = getenv('HOME');
dataRoot = fullfile(homeDir, 'ds005003');
projectRoot = fileparts(mfilename('fullpath'));
outDir = fullfile(projectRoot, 'results');

if ~isfolder(dataRoot)
    error('Cannot find dataset folder: %s', dataRoot);
end
if ~isfolder(outDir)
    mkdir(outDir);
end

subjectDirs = dir(fullfile(dataRoot, 'sub-*'));
subjectDirs = subjectDirs([subjectDirs.isdir]);

rows = {};
for s = 1:numel(subjectDirs)
    subjectID = subjectDirs(s).name;
    % Match both task-rest_bold.json and task-rest_run-01_bold.json forms.
    jsonFiles = dir(fullfile(dataRoot, subjectID, 'ses-*', 'func', ...
        '*task-rest*_bold.json'));

    for r = 1:numel(jsonFiles)
        jsonPath = fullfile(jsonFiles(r).folder, jsonFiles(r).name);
        niiPath = replace(jsonPath, '.json', '.nii.gz');
        status = "ok";
        x = NaN; y = NaN; z = NaN; nVolumes = NaN;
        TR = NaN; durationMin = NaN; nyquistHz = NaN;

        try
            if ~isfile(niiPath)
                error('Matching .nii.gz file not found');
            end
            meta = jsondecode(fileread(jsonPath));
            info = niftiinfo(niiPath);
            sz = info.ImageSize;
            x = sz(1); y = sz(2); z = sz(3);
            if numel(sz) < 4
                error('Image header does not report a 4D time dimension');
            end
            nVolumes = sz(4);
            TR = meta.RepetitionTime;
            durationMin = (nVolumes - 1) * TR / 60;
            nyquistHz = 1 / (2 * TR);
        catch ME
            status = "ERROR: " + string(ME.message);
        end

        rows(end + 1, :) = {string(subjectID), string(jsonFiles(r).name), ...
            x, y, z, nVolumes, TR, durationMin, nyquistHz, status}; %#ok<SAGROW>
    end
end

inventory = cell2table(rows, 'VariableNames', ...
    {'subject_id', 'json_file', 'x_voxels', 'y_voxels', 'z_voxels', ...
     'n_volumes', 'TR_seconds', 'duration_minutes', 'nyquist_Hz', 'status'});
outFile = fullfile(outDir, 'rest_scan_inventory.csv');
writetable(inventory, outFile);

disp(inventory);

