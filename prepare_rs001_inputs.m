% Decompress RS001 images into project work/ for SPM processing.
% The source dataset and downloaded atlas archive are left untouched.

projectRoot = fileparts(mfilename('fullpath'));
dataRoot = fullfile(getenv('HOME'), 'ds005003');
subjectID = 'sub-RS001';
sessionID = 'ses-1';
workDir = fullfile(projectRoot, 'work', subjectID);
if ~isfolder(workDir)
    mkdir(workDir);
end

sourceFiles = {
    fullfile(dataRoot, subjectID, sessionID, 'anat', ...
        [subjectID '_' sessionID '_T1w.nii.gz'])
    fullfile(dataRoot, subjectID, sessionID, 'func', ...
        [subjectID '_' sessionID '_task-rest_bold.nii.gz'])
    fullfile(projectRoot, 'atlases', ...
        'HarvardOxford-cort-maxprob-thr25-2mm.nii.gz')
};

for k = 1:numel(sourceFiles)
    if ~isfile(sourceFiles{k})
        error('Required compressed image not found: %s', sourceFiles{k});
    end
    [~, baseName] = fileparts(sourceFiles{k});
    outFile = fullfile(workDir, baseName);
    if ~isfile(outFile)
        gunzip(sourceFiles{k}, workDir);
        fprintf('Decompressed: %s\n', outFile);
    else
        fprintf('Already prepared: %s\n', outFile);
    end
end

fprintf('\nWorking copies are in %s\n', workDir);
fprintf('Original .nii.gz inputs were not changed.\n');
