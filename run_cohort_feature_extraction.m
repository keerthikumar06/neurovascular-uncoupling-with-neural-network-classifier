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

inventory = read_csv_preserving_headers(fullfile(projectRoot, 'results', ...
    'rest_scan_inventory.csv'));
inventory = inventory(inventory.status == "ok", :);
laterality = read_csv_preserving_headers(fullfile(projectRoot, 'results', ...
    'subject_tumor_laterality.csv'));
atlasGz = fullfile(projectRoot, 'atlases', ...
    'HarvardOxford-cort-maxprob-thr25-2mm.nii.gz');
subjectIDs = unique(inventory.subject_id, 'stable');

featuresFile = fullfile(projectRoot, 'results', ...
    'roi_features_all_pending_qc.csv');
manifestFile = fullfile(projectRoot, 'results', 'qc_review_manifest.csv');
if isfile(featuresFile), featuresAll = read_csv_preserving_headers(featuresFile);
else, featuresAll = table(); end
if isfile(manifestFile), qcManifest = read_manifest_csv(manifestFile);
else, qcManifest = table(); end
% Retry failed runs automatically; preserve completed runs as checkpoints.
if ~isempty(qcManifest)
    retry = qcManifest.registration_qc == "error";
    qcManifest(retry,:) = [];
end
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
    subjectComplete = subject_is_checkpointed(subjectRows, subjectID, ...
        qcManifest, featuresAll);
    anatomyDir = char(fullfile(workRoot, subjectID, 'anatomy'));
    if ~isfolder(anatomyDir), mkdir(anatomyDir); end

    anatGz = char(fullfile(dataRoot, subjectID, 'ses-1', 'anat', ...
        subjectID + "_ses-1_T1w.nii.gz"));
    t1File = ensure_unzipped(anatGz, anatomyDir);
    atlasFile = ensure_unzipped(atlasGz, anatomyDir);
    try
        [biasT1, nativeAtlas] = prepare_anatomy(t1File, atlasFile, anatomyDir);
    catch ME
        warning('Anatomy setup failed for %s: %s', subjectID, ME.message);
        subjectRows = inventory(inventory.subject_id == subjectID, :);
        for failedRi = 1:height(subjectRows)
            failedRun = erase(erase(subjectRows.json_file(failedRi), ...
                subjectID + "_"), '.json');
            if run_is_checkpointed(subjectID, failedRun, qcManifest, featuresAll)
                continue;
            end
            failRow = table(subjectID, failedRun, "", "", "error", ...
                'VariableNames', {'subject_id','run_id','t1_overlay', ...
                'epi_overlay','registration_qc'});
            if isempty(qcManifest), qcManifest = failRow;
            else, qcManifest = [qcManifest; failRow]; %#ok<AGROW>
            end
        end
        continue;
    end

    t1Overlay = fullfile(qcRoot, subjectID + "_T1_overlay.png");
    % Recreate this image on every pass; older files may contain SPM's
    % shared Graphics window captured from previous registrations.
    save_overlay(biasT1, ...
        fullfile(anatomyDir, 'T1_ROI_right.nii'), ...
        fullfile(anatomyDir, 'T1_ROI_left.nii'), t1Overlay);
    if subjectComplete
        subjectWorkDir = char(fullfile(workRoot, subjectID));
        if isfolder(subjectWorkDir), rmdir(subjectWorkDir, 's'); end
        fprintf('Refreshed T1 overlay; feature runs already saved for %s.\n', ...
            subjectID);
        continue;
    end

    for ri = 1:height(subjectRows)
        jsonName = subjectRows.json_file(ri);
        sessionID = "ses-1";
        jsonPath = fullfile(dataRoot, subjectID, sessionID, 'func', jsonName);
        boldGz = replace(jsonPath, '.json', '.nii.gz');
        runID = erase(erase(jsonName, subjectID + "_"), '.json');
        fprintf('\n[%d/%d] %s %s\n', ri, height(subjectRows), subjectID, runID);

        alreadySaved = run_is_checkpointed(subjectID, runID, ...
            qcManifest, featuresAll);
        if alreadySaved
            fprintf('Skipping checkpointed run %s %s.\n', subjectID, runID);
            continue;
        end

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
            writetable(featuresAll, featuresFile);
            writetable(qcManifest, manifestFile);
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
    if subject_is_checkpointed(subjectRows, subjectID, qcManifest, featuresAll)
        subjectWorkDir = char(fullfile(workRoot, subjectID));
        if isfolder(subjectWorkDir), rmdir(subjectWorkDir, 's'); end
        fprintf('Cleared reusable anatomy cache for completed %s.\n', subjectID);
    end
end

writetable(featuresAll, featuresFile);
writetable(qcManifest, manifestFile);
fprintf('\nSaved %d ROI rows to %s\n', height(featuresAll), featuresFile);
fprintf('Review overlay paths and set registration_qc to pass/fail in %s\n', ...
    manifestFile);
end

function T = read_csv_preserving_headers(fileName)
T = readtable(fileName, 'TextType', 'string', ...
    'VariableNamingRule', 'preserve');
fid = fopen(fileName, 'r');
if fid < 0, error('Could not open CSV header: %s', fileName); end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
header = fgetl(fid);
headers = strsplit(header, ',');
if numel(headers) ~= width(T)
    error('CSV header has %d fields but table has %d columns: %s', ...
        numel(headers), width(T), fileName);
end
T.Properties.VariableNames = headers;
end

function T = read_manifest_csv(fileName)
% Parse the five-column QC manifest explicitly. readtable can mis-detect
% extra columns for this small mixed-text CSV on some MATLAB installations.
fid = fopen(fileName, 'r');
if fid < 0, error('Could not open QC manifest: %s', fileName); end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
header = fgetl(fid);
headers = strsplit(header, ',');
expected = {'subject_id','run_id','t1_overlay','epi_overlay','registration_qc'};
if ~isequal(headers, expected)
    error('Unexpected QC manifest header in %s: %s', ...
        fileName, strjoin(headers, ', '));
end
C = textscan(fid, '%q%q%q%q%q', 'Delimiter', ',', ...
    'CollectOutput', false, 'ReturnOnError', false);
if any(cellfun(@numel, C) ~= numel(C{1}))
    error('QC manifest rows do not contain exactly five fields: %s', fileName);
end
T = table(string(C{1}), string(C{2}), string(C{3}), string(C{4}), ...
    string(C{5}), 'VariableNames', expected);
end

function done = subject_is_checkpointed(subjectRows, subjectID, manifest, features)
done = height(subjectRows) > 0;
for k = 1:height(subjectRows)
    runID = erase(erase(subjectRows.json_file(k), subjectID + "_"), '.json');
    if ~run_is_checkpointed(subjectID, runID, manifest, features)
        done = false;
        return;
    end
end
end

function done = run_is_checkpointed(subjectID, runID, manifest, features)
done = ~isempty(manifest) && any(manifest.subject_id == subjectID & ...
    manifest.run_id == runID & manifest.registration_qc ~= "error") && ...
    ~isempty(features) && any(features.subject_id == subjectID & ...
    features.run_id == runID);
end

function niiFile = ensure_unzipped(gzFile, outDir)
%MATLAB string paths are convenient in the cohort table, but SPM expects
%character vectors/cellstr for image filenames.
gzFile = char(gzFile);
outDir = char(outDir);
if ~isfile(gzFile)
    error('Missing compressed image: %s', gzFile);
end
[~, baseName] = fileparts(gzFile); %.nii.gz -> baseName includes .nii
niiFile = fullfile(outDir, baseName);
niiInfo = dir(niiFile);
validNifti = false;
if ~isempty(niiInfo) && niiInfo.bytes > 0
    try
        validate_nifti(niiFile);
        validNifti = true;
    catch
        validNifti = false;
    end
end
if ~validNifti
    if isfile(niiFile), delete(niiFile); end
    gunzip(gzFile, outDir);
    validate_nifti(niiFile); % catch truncated data, not only a valid header
end
end

function validate_nifti(fileName)
V = spm_vol(fileName);
if isempty(V), error('No image volumes found in %s.', fileName); end
% Read the final volume so truncated compressed/decompressed files are caught.
spm_read_vols(V(end));
end

function [biasT1, nativeAtlas] = prepare_anatomy(t1File, atlasFile, anatomyDir)
t1File = char(t1File);
atlasFile = char(atlasFile);
anatomyDir = char(anatomyDir);
[~, t1Base] = fileparts(t1File);
t1Base = char(t1Base);
inverseDef = fullfile(anatomyDir, ['iy_' t1Base '.nii']);
biasT1 = fullfile(anatomyDir, ['m' t1Base '.nii']);
nativeAtlas = fullfile(anatomyDir, ...
    'native_HarvardOxford-cort-maxprob-thr25-2mm.nii');

% Disk exhaustion during an earlier run can leave nonempty but unreadable
% NIfTI outputs. Remove those so SPM regenerates them from the source T1.
for checkFile = {biasT1, inverseDef, nativeAtlas}
    if isfile(checkFile{1})
        try
            validate_nifti(checkFile{1});
        catch
            delete(checkFile{1});
        end
    end
end

% The inverse deformation is needed only until the atlas has been warped.
% Avoid re-segmenting completed subjects when that large intermediate is
% removed after atlas creation.
needsSegmentation = ~isfile(biasT1) || ...
    (~isfile(nativeAtlas) && ~isfile(inverseDef));
if needsSegmentation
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
    batch{1}.spm.spatial.preproc.warp.write = [1 0];
    spm_jobman('run', batch);
end
if needsSegmentation && (~isfile(inverseDef) || ~isfile(biasT1))
    error('Segmentation outputs missing for %s.', t1File);
end

if ~isfile(nativeAtlas)
    if ~isfile(inverseDef)
        error('Inverse deformation missing before atlas warp for %s.', t1File);
    end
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
if isfile(inverseDef)
    delete(inverseDef);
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
boldGz = char(boldGz);
jsonPath = char(jsonPath);
nativeAtlas = char(nativeAtlas);
biasT1 = char(biasT1);
runDir = char(runDir);
qcRoot = char(qcRoot);
motionRoot = char(motionRoot);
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

% Run coregistration without SPM's interactive display. MATLAB R2025b's
% graphics API is incompatible with SPM25's display_results zoom call.
cflags = spm_get_defaults('coreg.estimate');
cflags.cost_fun = 'nmi'; cflags.sep = [4 2];
cflags.tol = [0.02 0.02 0.02 0.001 0.001 0.001 ...
    0.01 0.01 0.01 0.001 0.001 0.001];
cflags.fwhm = [7 7]; cflags.graphics = 0;
x = spm_coreg(biasT1, meanEpi, cflags);
Mcoreg = spm_matrix(x);
coregFiles = spm_select('expand', {meanEpi; boldCoreg});
for cj = 1:numel(coregFiles)
    oldMat = spm_get_space(coregFiles{cj});
    spm_get_space(coregFiles{cj}, Mcoreg\oldMat);
end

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
background = char(background);
rightFile = char(rightFile);
leftFile = char(leftFile);
pngFile = char(pngFile);
% Use same-grid voxel arrays directly. SPM orthviews can fail on some
% subject headers even when reslicing and ROI extraction are valid.
V = spm_vol(background); B = spm_read_vols(V);
R = spm_read_vols(spm_vol(rightFile)) > 0;
L = spm_read_vols(spm_vol(leftFile)) > 0;
if ~isequal(size(B),size(R),size(L))
    error('Overlay images do not share a voxel grid: %s', background);
end
B(~isfinite(B)) = 0;
positive = sort(B(B > 0));
if isempty(positive)
    lim = [min(B(:)) max(B(:))];
else
    lim = [positive(max(1,round(0.02*numel(positive)))), ...
        positive(max(1,round(0.98*numel(positive))))];
end
G = min(max((B-lim(1))./(lim(2)-lim(1)+eps),0),1);
xyz = round(V.mat \ [0; 0; 0; 1]); xyz = xyz(1:3)';
xyz = max([1 1 1], min(xyz, size(B)));
fig = figure('Visible','off','Color','w','Position',[100 100 1200 900]);
cleanup = onCleanup(@() close(fig)); %#ok<NASGU>
tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
planes = {G(:,:,xyz(3)), squeeze(G(:,xyz(2),:))', squeeze(G(xyz(1),:,:))'};
rplanes = {R(:,:,xyz(3)), squeeze(R(:,xyz(2),:))', squeeze(R(xyz(1),:,:))'};
lplanes = {L(:,:,xyz(3)), squeeze(L(:,xyz(2),:))', squeeze(L(xyz(1),:,:))'};
titles = {'Axial','Coronal','Sagittal'};
for k = 1:3
    rgb = repmat(planes{k},1,1,3);
    rgb(:,:,1) = max(rgb(:,:,1), 0.9*double(rplanes{k}));
    rgb(:,:,2) = max(rgb(:,:,2), 0.35*double(lplanes{k}));
    rgb(:,:,3) = max(rgb(:,:,3), double(lplanes{k}));
    nexttile; image(rgb); axis image off; title(titles{k});
end
exportgraphics(fig,pngFile,'Resolution',120);
end
