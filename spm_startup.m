% add SPM to MATLAB path
projectRoot = fileparts(mfilename('fullpath'));
spmDir = fullfile(fileparts(projectRoot), 'MATLAB', 'spm_25.01.02', 'spm');
if ~isfolder(spmDir)
    error('SPM folder not found: %s', spmDir);
end
addpath(spmDir);
spm('Defaults', 'fMRI');
spm_jobman('initcfg');
fprintf('SPM %s ready from %s\n', spm('Ver'), spmDir);
