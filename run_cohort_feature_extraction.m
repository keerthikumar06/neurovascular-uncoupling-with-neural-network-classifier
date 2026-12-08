function run_cohort_feature_extraction
%run the RS001 tested ROI workflow across valid rest runs
%outputs are candidates pending review of saved EPI overlays

projectRoot = fileparts(mfilename('fullpath'));
dataRoot = fullfile(getenv('HOME'), 'ds005003');
workRoot = fullfile(projectRoot, 'work', 'cohort_pipeline');
qcRoot = fullfile(projectRoot, 'results', 'qc');
motionRoot = fullfile(projectRoot, 'results', 'motion');
if ~isfolder(workRoot), mkdir(workRoot); end
if ~isfolder(qcRoot), mkdir(qcRoot); end
if ~isfolder(motionRoot), mkdir(motionRoot); end

if ~exist('spm', 'file')
    run(fullfile(projectRoot, 'spm_startup.m'));
end

inventory = readtable(fullfile(projectRoot, 'results', ...
    'rest_scan_inventory.csv'), 'TextType', 'string');
inventory = inventory(inventory.status == "ok", :);
laterality = readtable(fullfile(projectRoot, 'results', ...
    'subject_tumor_laterality.csv'), 'TextType', 'string');
atlasGz = fullfile(projectRoot, 'atlases', ...
    'HarvardOxford-cort-maxprob-thr25-2mm.nii.gz');
subjectIDs = unique(inventory.subject_id, 'stable');

featuresAll = table();
qcManifest = table();
roiNames = ["IFG_triangularis"; "IFG_opercularis"; "Precentral"; ...
    "STG_posterior"; "Postcentral"; "Intracalcarine"];
labelValues = [5; 6; 7; 10; 17; 24];

fprintf('Processing %d valid runs across %d participants.\n', ...
    height(inventory), numel(subjectIDs));
for si = 1:numel(subjectIDs)
    subjectID = subjectIDs(si);
    sideRow = laterality(laterality.subject_id == subjectID, :);
    if height(sideRow) ~= 1 || ~ismember(sideRow.tumor_side, ["left", "right"])
        warning('Skipping %s: laterality is not unambiguous.', subjectID);
        continue;
    end
    tumorSide = sideRow.tumor_side(1);
    subjectRows = inventory(inventory.subject_id == subjectID, :);
    anatomyDir = fullfile(workRoot, subjectID, 'anatomy');
    if ~isfolder(anatomyDir), mkdir(anatomyDir); end

    anatGz = fullfile(dataRoot, subjectID, 'ses-1', 'anat', ...
        subjectID + "_ses-1_T1w.nii.gz");
    t1File = ensure_unzipped(anatGz, anatomyDir);
    atlasFile = ensure_unzipped(atlasGz, anatomyDir);
    [biasT1, nativeAtlas] = prepare_anatomy(t1File, atlasFile, anatomyDir);

    t1Overlay = fullfile(qcRoot, subjectID + "_T1_overlay.png");
    if ~isfile(t1Overlay)
        save_overlay(biasT1, ...
            fullfile(anatomyDir, 'T1_ROI_right.nii'), ...
            fullfile(anatomyDir, 'T1_ROI_left.nii'), t1Overlay);
    end

    for ri = 1:height(subjectRows)
        jsonName = subjectRows.json_file(ri);
        sessionID = "ses-1";
        jsonPath = fullfile(dataRoot, subjectID, sessionID, 'func', jsonName);
        boldGz = replace(jsonPath, '.json', '.nii.gz');
        runID = erase(erase(jsonName, subjectID + "_"), '.json');
        fprintf('\n[%d/%d] %s %s\n', ri, height(subjectRows), subjectID, runID);

        runDir = tempname(fullfile(workRoot, subjectID));
        mkdir(runDir);
        completed = false;
        try
            runFeatures = process_run(subjectID, runID, tumorSide, ...
                boldGz, jsonPath, nativeAtlas, biasT1, runDir, ...
                qcRoot, motionRoot, roiNames, labelValues);
            epiOverlay = fullfile(qcRoot, ...
                subjectID + "_" + runID + "_EPI_overlay.png");
            qcRow = table(subjectID, runID, ...
                string(t1Overlay), string(epiOverlay), ...
                repmat("pending", 1, 1), 'VariableNames', ...
                {'subject_id','run_id','t1_overlay','epi_overlay', ...
                'registration_qc'});
            if isempty(featuresAll)
                featuresAll = runFeatures;
            else
                featuresAll = [featuresAll; runFeatures]; %#ok<AGROW>
            end
            if isempty(qcManifest)
                qcManifest = qcRow;
            else
                qcManifest = [qcManifest; qcRow]; %#ok<AGROW>
            end
            completed = true;
        catch ME
            warning('Failed %s %s: %s', subjectID, runID, ME.message);
            failRow = table(subjectID, runID, string(t1Overlay), ...
                "", "error", 'VariableNames', ...
                {'subject_id','run_id','t1_overlay','epi_overlay', ...
                'registration_qc'});
            if isempty(qcManifest)
                qcManifest = failRow;
            else
                qcManifest = [qcManifest; failRow]; %#ok<AGROW>
            end
        end
        if completed && isfolder(runDir)
            rmdir(runDir, 's');
        end
    end
end

featuresFile = fullfile(projectRoot, 'results', ...
    'roi_features_all_pending_qc.csv');
manifestFile = fullfile(projectRoot, 'results', 'qc_review_manifest.csv');
writetable(featuresAll, featuresFile);
writetable(qcManifest, manifestFile);
fprintf('\nSaved %d ROI rows to %s\n', height(featuresAll), featuresFile);
fprintf('Review overlay paths and set registration_qc to pass/fail in %s\n', ...
    manifestFile);
end

function niiFile = ensure_unzipped(gzFile, outDir)
if ~isfile(gzFile)
    error('Missing compressed image: %s', gzFile);
end
[~, baseName] = fileparts(gzFile); %.nii.gz -> baseName includes .nii
niiFile = fullfile(outDir, baseName);
if ~isfile(niiFile)
    gunzip(gzFile, outDir);
end
end

function [biasT1, nativeAtlas] = prepare_anatomy(t1File, atlasFile, anatomyDir)
[~, t1Base] = fileparts(t1File);
t1Base = char(t1Base);
inverseDef = fullfile(anatomyDir, ['iy_' t1Base '.nii']);
biasT1 = fullfile(anatomyDir, ['m' t1Base '.nii']);
nativeAtlas = fullfile(anatomyDir, ...
    'native_HarvardOxford-cort-maxprob-thr25-2mm.nii');

if ~isfile(inverseDef) || ~isfile(biasT1)
    tpm = fullfile(spm('dir'), 'tpm', 'TPM.nii');
    ngaus = [1 1 2 3 4 2];
    batch = {};
    batch{1}.spm.spatial.preproc.channel.vols = {t1File};
    batch{1}.spm.spatial.preproc.channel.biasreg = 0.001;
    batch{1}.spm.spatial.preproc.channel.biasfwhm = 60;
    batch{1}.spm.spatial.preproc.channel.write = [0 1];
    for c = 1:6
        batch{1}.spm.spatial.preproc.tissue(c).tpm = {
            sprintf('%s,%d', tpm, c)};
        batch{1}.spm.spatial.preproc.tissue(c).ngaus = ngaus(c);
        batch{1}.spm.spatial.preproc.tissue(c).native = [0 0];
        batch{1}.spm.spatial.preproc.tissue(c).warped = [0 0];
    end
    batch{1}.spm.spatial.preproc.warp.write = [1 1];
    spm_jobman('run', batch);
end
if ~isfile(inverseDef) || ~isfile(biasT1)
    error('Segmentation outputs missing for %s.', t1File);
end

if ~isfile(nativeAtlas)
    batch = {};
    batch{1}.spm.util.defs.comp{1}.def = {inverseDef};
    batch{1}.spm.util.defs.out{1}.pull.fnames = {atlasFile};
    batch{1}.spm.util.defs.out{1}.pull.savedir.saveusr = {anatomyDir};
    batch{1}.spm.util.defs.out{1}.pull.interp = 0;
    batch{1}.spm.util.defs.out{1}.pull.mask = 1;
    batch{1}.spm.util.defs.out{1}.pull.fwhm = [0 0 0];
    batch{1}.spm.util.defs.out{1}.pull.prefix = 'native_';
    spm_jobman('run', batch);
end
if ~isfile(nativeAtlas)
    error('Native-space atlas missing for %s.', t1File);
end

%bilateral high-resolution QC masks from the atlas label map
V = spm_vol(nativeAtlas);
L = round(spm_read_vols(V));
[x,y,z] = ndgrid(1:V.dim(1),1:V.dim(2),1:V.dim(3));
worldX = V.mat(1,1).*x + V.mat(1,2).*y + V.mat(1,3).*z + V.mat(1,4);
selected = ismember(L, [5 6 7 10 17 24]);
right = selected & worldX > 0;
left = selected & worldX < 0;
Vo = V; Vo.dt = [spm_type('uint8') 0]; Vo.n = [1 1];
Vr = Vo; Vr.fname = fullfile(anatomyDir, 'T1_ROI_right.nii');
spm_write_vol(Vr, uint8(right));
Vl = Vo; Vl.fname = fullfile(anatomyDir, 'T1_ROI_left.nii');
spm_write_vol(Vl, uint8(left));
end

function features = process_run(subjectID, runID, tumorSide, boldGz, ...
    jsonPath, nativeAtlas, biasT1, runDir, qcRoot, motionRoot, ...
    roiNames, labelValues)
boldFile = ensure_unzipped(boldGz, runDir);
[~, boldBase] = fileparts(boldFile);
boldBase = char(boldBase);
scans = spm_select('expand', boldFile);
nTime = size(scans, 1);
if nTime < 40
    error('Unexpectedly short resting run (%d volumes): %s', nTime, boldFile);
end

eflags.quality = 0.9; eflags.sep = 4; eflags.fwhm = 5;
eflags.rtm = 1; eflags.interp = 2; eflags.wrap = [0 0 0];
eflags.graphics = 0;
spm_realign(scans, eflags);
rflags.which = [2 1]; rflags.interp = 4;
rflags.wrap = [0 0 0]; rflags.mask = 1; rflags.mean = 1;
rflags.prefix = 'r';
spm_reslice(scans, rflags);

rpFile = fullfile(runDir, ['rp_' boldBase '.txt']);
if isfile(rpFile)
    copyfile(rpFile, fullfile(motionRoot, ...
        subjectID + "_" + runID + "_motion.txt"), 'f');
end
meanSource = fullfile(runDir, ['mean' boldBase '.nii']);
boldSource = fullfile(runDir, ['r' boldBase '.nii']);
meanEpi = fullfile(runDir, ['meanCoreg_' boldBase '.nii']);
boldCoreg = fullfile(runDir, ['coreg_' boldBase '.nii']);
copyfile(meanSource, meanEpi, 'f');
copyfile(boldSource, boldCoreg, 'f');

batch = {};
batch{1}.spm.spatial.coreg.estimate.ref = {biasT1};
batch{1}.spm.spatial.coreg.estimate.source = {meanEpi};
batch{1}.spm.spatial.coreg.estimate.other = {boldCoreg};
batch{1}.spm.spatial.coreg.estimate.eoptions.cost_fun = 'nmi';
batch{1}.spm.spatial.coreg.estimate.eoptions.sep = [4 2];
batch{1}.spm.spatial.coreg.estimate.eoptions.tol = ...
    [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
batch{1}.spm.spatial.coreg.estimate.eoptions.fwhm = [7 7];
spm_jobman('run', batch);

Pbold = char(meanEpi, boldCoreg);
bflags.mask = 0; bflags.mean = 0; bflags.interp = 4;
bflags.which = [1 0]; bflags.wrap = [0 0 0]; bflags.prefix = 'c';
spm_reslice(Pbold, bflags);
commonBold = fullfile(runDir, ['ccoreg_' boldBase '.nii']);
Vbold = spm_vol(commonBold);
[sameGrid, msg] = spm_check_orientations(Vbold, false);
if ~sameGrid
    error('BOLD common-grid reslice failed: %s', msg);
end

atlasRun = fullfile(runDir, 'native_HarvardOxford-cort-maxprob-thr25-2mm.nii');
copyfile(nativeAtlas, atlasRun, 'f');
P = char(meanEpi, atlasRun);
aflags.mask = 0; aflags.mean = 0; aflags.interp = 0;
aflags.which = [1 0]; aflags.wrap = [0 0 0]; aflags.prefix = 'epi_';
spm_reslice(P, aflags);
atlasEpi = fullfile(runDir, ...
    'epi_native_HarvardOxford-cort-maxprob-thr25-2mm.nii');
Vmean = spm_vol(meanEpi);
Vatlas = spm_vol(atlasEpi);
[sameGrid, msg] = spm_check_orientations([Vbold(:); Vatlas; Vmean], false);
if ~sameGrid
    error('Atlas, EPI, and BOLD frames do not share a grid: %s', msg);
end

metadata = jsondecode(fileread(jsonPath));
TR = metadata.RepetitionTime;
features = extract_run_features(subjectID, runID, tumorSide, TR, ...
    Vbold, Vatlas, Vmean, roiNames, labelValues);

L = round(spm_read_vols(Vatlas));
M = spm_read_vols(Vmean);
[right,left] = make_side_masks(Vatlas, L, M > 0, labelValues);
rightFile = fullfile(runDir, 'EPI_ROI_right.nii');
leftFile = fullfile(runDir, 'EPI_ROI_left.nii');
write_mask(Vatlas, rightFile, right);
write_mask(Vatlas, leftFile, left);
overlayFile = fullfile(qcRoot, subjectID + "_" + runID + "_EPI_overlay.png");
save_overlay(meanEpi, rightFile, leftFile, overlayFile);
features.registration_qc(:) = "pending";
features.epi_overlay = repmat(string(overlayFile), height(features), 1);
end

function features = extract_run_features(subjectID, runID, tumorSide, TR, ...
    Vbold, Vatlas, Vmean, roiNames, labelValues)
L = round(spm_read_vols(Vatlas));
meanEPI = spm_read_vols(Vmean);
[x,y,z] = ndgrid(1:Vatlas.dim(1),1:Vatlas.dim(2),1:Vatlas.dim(3));
worldX = Vatlas.mat(1,1).*x + Vatlas.mat(1,2).*y + ...
    Vatlas.mat(1,3).*z + Vatlas.mat(1,4);
inBrain = isfinite(meanEPI) & meanEPI > 0;
nRows = numel(labelValues) * 2;
roiMasks = cell(nRows,1); roiTS = nan(nRows,numel(Vbold));
subject_id = repmat(string(subjectID),nRows,1);
run_id = repmat(string(runID),nRows,1);
roi = strings(nRows,1); hemisphere = strings(nRows,1);
tumor_side = repmat(string(tumorSide),nRows,1);
label = nan(nRows,1); n_voxels = zeros(nRows,1);
qc_status = strings(nRows,1);
row = 0;
for r = 1:numel(labelValues)
    for side = ["left","right"]
        row = row + 1; roi(row) = roiNames(r); hemisphere(row) = side;
        label(row) = double(side == tumorSide);
        sideMask = (side == "right" & worldX > 0) | ...
            (side == "left" & worldX < 0);
        roiMasks{row} = L == labelValues(r) & sideMask & inBrain;
        n_voxels(row) = nnz(roiMasks{row});
        qc_status(row) = "ok";
        if n_voxels(row) < 10
            qc_status(row) = "insufficient_voxels";
        end
    end
end

%reading one 3D frame at a time to keep memory low for larger scans.
for t = 1:numel(Vbold)
    Y = spm_read_vols(Vbold(t));
    for r = 1:nRows
        if n_voxels(r) >= 10
            roiTS(r,t) = mean(Y(roiMasks{r}), 'omitnan');
        end
    end
end

TR_seconds = repmat(TR,nRows,1); mean_raw_bold = nan(nRows,1);
mean_psc = nan(nRows,1); std_psc = nan(nRows,1);
variance_psc = nan(nRows,1); skew_psc = nan(nRows,1);
kurtosis_psc = nan(nRows,1); log_power_0_01_0_03 = nan(nRows,1);
log_power_0_03_0_1 = nan(nRows,1); fs = 1/TR;
for r = 1:nRows
    if n_voxels(r) < 10, continue; end
    s = roiTS(r,:); baseline = mean(s,'omitnan');
    if ~isfinite(baseline) || baseline <= 0 || any(~isfinite(s))
        qc_status(r) = "invalid_time_series"; continue;
    end
    mean_raw_bold(r) = baseline;
    psc = 100 .* (s ./ baseline - 1); mean_psc(r) = mean(psc);
    a = detrend(psc(:),1); a = a - mean(a);
    sigma = sqrt(mean(a.^2));
    if sigma <= eps, qc_status(r) = "constant_time_series"; continue; end
    q = a ./ sigma;
    std_psc(r) = sigma; variance_psc(r) = sigma^2;
    skew_psc(r) = mean(q.^3); kurtosis_psc(r) = mean(q.^4)-3;
    nTime = numel(a); nfft = 2^nextpow2(nTime);
    win = 0.5 - 0.5*cos(2*pi*(0:nTime-1)'/(nTime-1));
    X = fft(a.*win,nfft);
    Pxx = abs(X(1:nfft/2+1)).^2 ./ (fs*sum(win.^2));
    Pxx(2:end-1) = 2.*Pxx(2:end-1);
    f = (0:nfft/2)'*(fs/nfft); df = fs/nfft;
    p1 = sum(Pxx(f>=0.01 & f<0.03))*df;
    p2 = sum(Pxx(f>=0.03 & f<=0.10))*df;
    log_power_0_01_0_03(r) = log(p1+eps);
    log_power_0_03_0_1(r) = log(p2+eps);
end

features = table(subject_id,run_id,roi,hemisphere,tumor_side,label, ...
    n_voxels,qc_status,TR_seconds,mean_raw_bold,mean_psc,std_psc, ...
    variance_psc,skew_psc,kurtosis_psc,log_power_0_01_0_03, ...
    log_power_0_03_0_1,repmat("pending",nRows,1), ...
    'VariableNames', {'subject_id','run_id','roi','hemisphere', ...
    'tumor_side','label','n_voxels','qc_status','TR_seconds', ...
    'mean_raw_bold','mean_psc','std_psc','variance_psc','skew_psc', ...
    'kurtosis_psc','log_power_0_01_0_03','log_power_0_03_0_1', ...
    'registration_qc'});
features.Properties.VariableNames{'log_power_0_01_0_03'} = ...
    'log_power_0.01_0.03';
features.Properties.VariableNames{'log_power_0_03_0_1'} = ...
    'log_power_0.03_0.1';
end

function [right,left] = make_side_masks(V,L,brainMask,labelValues)
[x,y,z] = ndgrid(1:V.dim(1),1:V.dim(2),1:V.dim(3));
worldX = V.mat(1,1).*x + V.mat(1,2).*y + V.mat(1,3).*z + V.mat(1,4);
selected = ismember(L,labelValues) & brainMask;
right = selected & worldX > 0; left = selected & worldX < 0;
end

function write_mask(V,fileName,mask)
Vo = V; Vo.fname = fileName; Vo.dt = [spm_type('uint8') 0]; Vo.n = [1 1];
spm_write_vol(Vo,uint8(mask));
end

function save_overlay(background,rightFile,leftFile,pngFile)
fig = spm_figure('GetWin','Graphics');
set(fig,'Units','pixels','Position',[100 100 1100 850]);
clear global st
h = spm_orthviews('Image',background,[0.02 0.02 0.96 0.90],fig);
spm_orthviews('AddColouredImage',h,rightFile,[1 0 0]);
spm_orthviews('AddColouredImage',h,leftFile,[0 0.4 1]);
spm_orthviews('Reposition',[0 -20 30]);
drawnow;
exportgraphics(fig,pngFile,'Resolution',120);
end
