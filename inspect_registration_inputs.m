% Inspect uncompressed images before building registration steps.
% Run spm_startup.m and prepare_rs001_inputs.m first.

projectRoot = fileparts(mfilename('fullpath'));
subjectID = 'sub-RS001';
workDir = fullfile(projectRoot, 'work', subjectID);
anatFile = fullfile(workDir, [subjectID '_ses-1_T1w.nii']);
boldFile = fullfile(workDir, [subjectID '_ses-1_task-rest_bold.nii']);
atlasFile = fullfile(workDir, ...
    'HarvardOxford-cort-maxprob-thr25-2mm.nii');

inputFiles = {anatFile, boldFile, atlasFile};
for k = 1:numel(inputFiles)
    if ~isfile(inputFiles{k})
        error('Required image not found: %s', inputFiles{k});
    end
end

fprintf('SPM version: %s\n', spm('Ver'));
for k = 1:numel(inputFiles)
    V = spm_vol(inputFiles{k});
    voxelSize = sqrt(sum(V(1).mat(1:3, 1:3).^2, 1));
    fprintf('\n%s\n', inputFiles{k});
    fprintf('  Dimensions: %s\n', mat2str(V(1).dim));
    fprintf('  Voxel sizes (mm): %s\n', mat2str(voxelSize, 4));
    fprintf('  Number of volumes: %d\n', numel(V));
    fprintf('  World origin (mm): %s\n', ...
        mat2str(V(1).mat(1:3, 4)', 4));
end

fprintf(['\nThis is a header check only. The atlas is in standard space; ' ...
    'do not extract ROI signals until registration and visual QC are complete.\n']);
