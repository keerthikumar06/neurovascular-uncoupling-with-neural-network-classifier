% Motion-correct RS001 resting-state BOLD with SPM, then save motion QC.
% Run spm_startup and prepare_rs001_inputs first.

projectRoot = fileparts(mfilename('fullpath'));
workDir = fullfile(projectRoot, 'work', 'sub-RS001');
realignDir = fullfile(workDir, 'realignment');
if ~isfolder(realignDir)
    mkdir(realignDir);
end

sourceBold = fullfile(workDir, ...
    'sub-RS001_ses-1_task-rest_bold.nii');
realignBold = fullfile(realignDir, ...
    'sub-RS001_ses-1_task-rest_bold.nii');
meanFile = fullfile(realignDir, ...
    'meansub-RS001_ses-1_task-rest_bold.nii');
rpFile = fullfile(realignDir, ...
    'rp_sub-RS001_ses-1_task-rest_bold.txt');

if ~exist('spm', 'file')
    error('Run spm_startup.m first so SPM is on the MATLAB path.');
end
if ~isfile(sourceBold)
    error('Run prepare_rs001_inputs.m first. Missing: %s', sourceBold);
end

if ~isfile(meanFile) || ~isfile(rpFile)
    % Keep the decompressed source separate from SPM-generated outputs.
    if ~isfile(realignBold)
        copyfile(sourceBold, realignBold);
    end
    scans = spm_select('expand', realignBold);
    if size(scans, 1) ~= 80
        error('Expected 80 BOLD volumes; SPM found %d.', size(scans, 1));
    end

    eflags.quality = 0.9;
    eflags.sep = 4;
    eflags.fwhm = 5;
    eflags.rtm = 1;
    eflags.interp = 2;
    eflags.wrap = [0 0 0];
    eflags.graphics = 0;
    spm_realign(scans, eflags);

    rflags.which = [2 1]; % reslice every volume and write the mean image
    rflags.interp = 4;
    rflags.wrap = [0 0 0];
    rflags.mask = 1;
    rflags.mean = 1;
    rflags.prefix = 'r';
    spm_reslice(scans, rflags);
else
    fprintf('Reusing existing realignment outputs in %s\n', realignDir);
end

if ~isfile(rpFile) || ~isfile(meanFile)
    error('SPM did not create the expected motion or mean-image output.');
end

motion = readmatrix(rpFile);
if size(motion, 1) ~= 80 || size(motion, 2) ~= 6
    error('Expected an 80-by-6 motion parameter file; got %s.', ...
        mat2str(size(motion)));
end

translation = motion(:, 1:3);
rotationDeg = motion(:, 4:6) * (180 / pi);
fprintf('Realigned 80 volumes.\n');
fprintf('Maximum translation range by axis (mm): %s\n', ...
    mat2str(max(translation, [], 1) - min(translation, [], 1), 4));
fprintf('Maximum rotation range by axis (degrees): %s\n', ...
    mat2str(max(rotationDeg, [], 1) - min(rotationDeg, [], 1), 4));
fprintf('Mean BOLD image: %s\nMotion parameters: %s\n', meanFile, rpFile);

fig = figure('Color', 'w', 'Name', 'RS001 motion QC');
subplot(2, 1, 1);
plot(translation, 'LineWidth', 1);
ylabel('Translation (mm)');
legend({'x', 'y', 'z'}, 'Location', 'best');
grid on;
subplot(2, 1, 2);
plot(rotationDeg, 'LineWidth', 1);
xlabel('Volume');
ylabel('Rotation (degrees)');
legend({'pitch', 'roll', 'yaw'}, 'Location', 'best');
grid on;
qcFile = fullfile(projectRoot, 'results', 'RS001_motion_parameters.png');
exportgraphics(fig, qcFile, 'Resolution', 150);
fprintf('Motion plot saved to: %s\n', qcFile);
