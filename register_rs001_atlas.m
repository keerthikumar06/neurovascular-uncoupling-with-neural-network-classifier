%warps Harvard-Oxford cortical labels into RS001 resting-state BOLD space
%runs spm_startup, prepare_rs001_inputs, and realign_rs001 first
%creates candidate masks for visual review w/o extract signals

projectRoot = fileparts(mfilename('fullpath'));
workDir = fullfile(projectRoot, 'work', 'sub-RS001');
realignDir = fullfile(workDir, 'realignment');
registrationDir = fullfile(workDir, 'registration');
if ~isfolder(registrationDir)
    mkdir(registrationDir);
end

t1File = fullfile(workDir, 'sub-RS001_ses-1_T1w.nii');
atlasFile = fullfile(workDir, ...
    'HarvardOxford-cort-maxprob-thr25-2mm.nii');
inverseDef = fullfile(workDir, 'iy_sub-RS001_ses-1_T1w.nii');
biasT1 = fullfile(workDir, 'msub-RS001_ses-1_T1w.nii');
nativeAtlas = fullfile(workDir, ...
    'native_HarvardOxford-cort-maxprob-thr25-2mm.nii');

meanSource = fullfile(realignDir, ...
    'meansub-RS001_ses-1_task-rest_bold.nii');
boldSource = fullfile(realignDir, ...
    'rsub-RS001_ses-1_task-rest_bold.nii');
meanEpi = fullfile(registrationDir, ...
    'meansub-RS001_ses-1_task-rest_bold.nii');
boldEpi = fullfile(registrationDir, ...
    'rsub-RS001_ses-1_task-rest_bold.nii');
atlasEpi = fullfile(workDir, ...
    'epi_native_HarvardOxford-cort-maxprob-thr25-2mm.nii');

requiredFiles = {t1File, atlasFile, meanSource, boldSource};
for k = 1:numel(requiredFiles)
    if ~isfile(requiredFiles{k})
        error('Run the previous setup steps first. Missing: %s', ...
            requiredFiles{k});
    end
end
if ~exist('spm', 'file')
    error('Run spm_startup.m first so SPM is on the MATLAB path.');
end

%segment T1 and save both deformation directions
%inverse field maps standard-space atlas coordinates
%into this subject's T1 space.
if ~isfile(inverseDef) || ~isfile(biasT1)
    tpm = fullfile(spm('dir'), 'tpm', 'TPM.nii');
    ngaus = [1 1 2 3 4 2];
    matlabbatch = {};
    matlabbatch{1}.spm.spatial.preproc.channel.vols = {t1File};
    matlabbatch{1}.spm.spatial.preproc.channel.biasreg = 0.001;
    matlabbatch{1}.spm.spatial.preproc.channel.biasfwhm = 60;
    matlabbatch{1}.spm.spatial.preproc.channel.write = [0 1];
    for c = 1:6
        matlabbatch{1}.spm.spatial.preproc.tissue(c).tpm = {
            sprintf('%s,%d', tpm, c)};
        matlabbatch{1}.spm.spatial.preproc.tissue(c).ngaus = ngaus(c);
        matlabbatch{1}.spm.spatial.preproc.tissue(c).native = [0 0];
        matlabbatch{1}.spm.spatial.preproc.tissue(c).warped = [0 0];
    end
    matlabbatch{1}.spm.spatial.preproc.warp.write = [1 1];
    spm_jobman('run', matlabbatch);
else
    fprintf('Reusing existing T1 segmentation outputs.\n');
end

if ~isfile(inverseDef) || ~isfile(biasT1)
    error('SPM did not create the expected inverse deformation and bias-corrected T1.');
end

%discrete atlas labels into subject's anatomical space.
if ~isfile(nativeAtlas)
    matlabbatch = {};
    matlabbatch{1}.spm.util.defs.comp{1}.def = {inverseDef};
    matlabbatch{1}.spm.util.defs.out{1}.pull.fnames = {atlasFile};
    matlabbatch{1}.spm.util.defs.out{1}.pull.savedir.saveusr = {workDir};
    matlabbatch{1}.spm.util.defs.out{1}.pull.interp = 0;
    matlabbatch{1}.spm.util.defs.out{1}.pull.mask = 1;
    matlabbatch{1}.spm.util.defs.out{1}.pull.fwhm = [0 0 0];
    matlabbatch{1}.spm.util.defs.out{1}.pull.prefix = 'native_';
    spm_jobman('run', matlabbatch);
else
    fprintf('Reusing existing subject-space atlas.\n');
end

if ~isfile(nativeAtlas)
    error('SPM did not create the subject-space atlas: %s', nativeAtlas);
end

%clean EPI copies so coregistration never changes the realignment outputs
%coregister the mean EPI to the T1
%carry the same transform to the realigned 4D run
%reslice the atlas onto the EPI grid
copyfile(meanSource, meanEpi, 'f');
copyfile(boldSource, boldEpi, 'f');
sourceBoldMat = [boldSource '.mat'];
targetBoldMat = [boldEpi '.mat'];
if isfile(sourceBoldMat)
    copyfile(sourceBoldMat, targetBoldMat, 'f');
elseif isfile(targetBoldMat)
    delete(targetBoldMat);
end

matlabbatch = {};
matlabbatch{1}.spm.spatial.coreg.estimate.ref = {biasT1};
matlabbatch{1}.spm.spatial.coreg.estimate.source = {meanEpi};
matlabbatch{1}.spm.spatial.coreg.estimate.other = {boldEpi};
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.cost_fun = 'nmi';
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.sep = [4 2];
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.tol = ...
    [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.fwhm = [7 7];
spm_jobman('run', matlabbatch);

% The estimate step updates spatial headers but does not resample the BOLD
% voxels. Reslice every frame to the mean-EPI grid before voxelwise reading.
Pbold = char(meanEpi, boldEpi);
bflags.mask = 0;
bflags.mean = 0;
bflags.interp = 4;
bflags.which = [1 0];
bflags.wrap = [0 0 0];
bflags.prefix = 'c';
spm_reslice(Pbold, bflags);
commonGridBold = fullfile(registrationDir, ...
    'crsub-RS001_ses-1_task-rest_bold.nii');
if ~isfile(commonGridBold)
    error('Could not find BOLD resliced to the mean-EPI grid: %s', ...
        commonGridBold);
end
Vcommon = spm_vol(commonGridBold);
[sameGrid, gridMessage] = spm_check_orientations(Vcommon, false);
if ~sameGrid
    error('BOLD frames still do not share a voxel grid after reslicing: %s', ...
        gridMessage);
end

%nearest neighbour interpolation preserves integer atlas labels
P = char(meanEpi, nativeAtlas);
rflags.mask = 0;
rflags.mean = 0;
rflags.interp = 0;
rflags.which = [1 0];
rflags.wrap = [0 0 0];
rflags.prefix = 'epi_';
spm_reslice(P, rflags);
if ~isfile(atlasEpi)
    error('Could not find atlas resliced to EPI space: %s', atlasEpi);
end

%fsl XML indices are zero-based relative to max-probability label values
%candidate parcels bilateral for first visual inspection
%values: IFG pars triangularis=5, pars opercularis=6, Precentral=7,
%posterior STG=10, Postcentral=17, Intracalcarine=24
roiLabelValues = [5 6 7 10 17 24];
V = spm_vol(atlasEpi);
labelData = round(spm_read_vols(V));
presentValues = unique(labelData(:))';
missingValues = setdiff(roiLabelValues, presentValues);
if ~isempty(missingValues)
    error('Expected atlas label values are missing after resampling: %s', ...
        mat2str(missingValues));
end

selectedMask = ismember(labelData, roiLabelValues);
% SPM/MNI world x>0 is the right hemisphere; x<0 is the left.
[xGrid, yGrid, zGrid] = ndgrid(1:V.dim(1), 1:V.dim(2), 1:V.dim(3));
worldX = V.mat(1, 1) .* xGrid + V.mat(1, 2) .* yGrid + ...
    V.mat(1, 3) .* zGrid + V.mat(1, 4);
rightMask = selectedMask & worldX > 0;
leftMask = selectedMask & worldX < 0;

rightMaskFile = fullfile(workDir, 'epi_selected_ROI_right.nii');
leftMaskFile = fullfile(workDir, 'epi_selected_ROI_left.nii');
Vout = V;
Vout.dt = [spm_type('uint8') 0];
Vout.n = [1 1];
Vout.descrip = 'Harvard-Oxford candidate ROI; visual QC required';
Vright = Vout;
Vright.fname = rightMaskFile;
spm_write_vol(Vright, uint8(rightMask));
Vleft = Vout;
Vleft.fname = leftMaskFile;
spm_write_vol(Vleft, uint8(leftMask));

fprintf('\nCoregistered mean EPI: %s\n', meanEpi);
fprintf('Subject-space atlas resliced to EPI: %s\n', atlasEpi);
fprintf('Right-hemisphere candidate voxels: %d\n', nnz(rightMask));
fprintf('Left-hemisphere candidate voxels: %d\n', nnz(leftMask));
fprintf(['The EPI grid is about 3.9 x 3.9 x 4 mm']);

% Save the same atlas candidates on the native T1 grid for clearer review.
% BOLD sampling will still use the lower-resolution EPI grid.
VT1 = spm_vol(nativeAtlas);
t1Labels = round(spm_read_vols(VT1));
[xT1, yT1, zT1] = ndgrid(1:VT1.dim(1), 1:VT1.dim(2), 1:VT1.dim(3));
worldXT1 = VT1.mat(1, 1) .* xT1 + VT1.mat(1, 2) .* yT1 + ...
    VT1.mat(1, 3) .* zT1 + VT1.mat(1, 4);
t1Selected = ismember(t1Labels, roiLabelValues);
t1RightMask = t1Selected & worldXT1 > 0;
t1LeftMask = t1Selected & worldXT1 < 0;
VT1out = VT1;
VT1out.dt = [spm_type('uint8') 0];
VT1out.n = [1 1];
VT1out.descrip = 'Harvard-Oxford candidate ROI on T1 grid; QC only';
t1RightFile = fullfile(workDir, 'T1_selected_ROI_right.nii');
t1LeftFile = fullfile(workDir, 'T1_selected_ROI_left.nii');
VT1right = VT1out;
VT1right.fname = t1RightFile;
spm_write_vol(VT1right, uint8(t1RightMask));
VT1left = VT1out;
VT1left.fname = t1LeftFile;
spm_write_vol(VT1left, uint8(t1LeftMask));
graphicsFig = spm_figure('GetWin', 'Graphics');
set(graphicsFig, 'Units', 'pixels', 'Position', [100 100 1100 850]);
% Reinitialize orthviews in case the SPM Graphics window was closed/recreated.
clear global st
viewHandle = spm_orthviews('Image', biasT1, [0.02 0.02 0.96 0.90], graphicsFig);
spm_orthviews('AddColouredImage', viewHandle, t1RightFile, [1 0 0]);
spm_orthviews('AddColouredImage', viewHandle, t1LeftFile, [0 0.4 1]);
spm_orthviews('Reposition', [0 0 0]);
