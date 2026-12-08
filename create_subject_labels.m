%% subject-level tumor laterality table from BIDS demographics
%creates metadata for ROI labels; no ROI transforming

clear; clc;

homeDir = getenv('HOME');
dataRoot = fullfile(homeDir, 'ds005003');
demographicsFile = fullfile(dataRoot, 'patient_demographics.csv');
projectRoot = fileparts(mfilename('fullpath'));
outDir = fullfile(projectRoot, 'results');

if ~isfile(demographicsFile)
    error('Cannot find demographics file: %s', demographicsFile);
end
if ~isfolder(outDir)
    mkdir(outDir);
end

%preserve source column names with the supplied CSV
demographics = readtable(demographicsFile, 'VariableNamingRule', 'preserve', ...
    'TextType', 'string');
idText = strip(string(demographics.('Patient ID (N = 35)')));
locationText = strip(string(demographics.('Tumor Location')));

%normalize IDs from "RS 001" to BIDS IDs "sub-RS001"
subjectID = "sub-" + replace(idText, " ", "");

%only keep subjects with local data folders
localDirs = dir(fullfile(dataRoot, 'sub-*'));
localDirs = localDirs([localDirs.isdir]);
localSubjects = string({localDirs.name})';
keep = ismember(subjectID, localSubjects);
subjectID = subjectID(keep);
locationText = locationText(keep);

% Normalize case before correcting the source CSV typo "Rght".
locationNorm = lower(locationText);
locationNorm = replace(locationNorm, "rght", "right");
hasLeft = contains(locationNorm, "left");
hasRight = contains(locationNorm, "right");
tumorSide = repmat("unclear", size(locationNorm));
tumorSide(hasLeft & ~hasRight) = "left";
tumorSide(hasRight & ~hasLeft) = "right";
tumorSide(hasLeft & hasRight) = "bilateral_or_multiple";

labels = table(subjectID, locationText, tumorSide, ...
    'VariableNames', {'subject_id', 'tumor_location_text', 'tumor_side'});
outFile = fullfile(outDir, 'subject_tumor_laterality.csv');
writetable(labels, outFile);

disp(labels);
fprintf('\nLocal subjects mapped: %d\n', height(labels));
fprintf('Tumor side counts:\n');
disp(groupsummary(labels, 'tumor_side'));
fprintf('Saved to: %s\n', outFile);
