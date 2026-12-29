function Z01_preprocessPipeline_bin_sub_MC_(INPUT_ROOT, RESULT_ROOT)
%% Widefield Calcium Imaging: Preprocessing + Motion Correction Pipeline

% WIDE-CAT: A low-cost, open-source toolbox for widefield calcium imaging
% and voxel-based analysis, with optional structural enhancement via
% deconvolution or computational sectioning.
% Copyright (C) 2025 Gokul Rajan
%
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program. If not, see <https://www.gnu.org/licenses/>.

% Resize TIFF frames, estimate plane-wise shifts with NoRMCorre, and save
% the registered movie and motion metrics for each recording folder.
narginchk(2, 2);
INPUT_ROOT = char(INPUT_ROOT);
RESULT_ROOT = char(RESULT_ROOT);
if ~isfolder(INPUT_ROOT)
    error('Input folder does not exist: %s', INPUT_ROOT);
end
if ~isfolder(RESULT_ROOT)
    mkdir(RESULT_ROOT);
end
[~, inputInfo] = fileattrib(INPUT_ROOT);
[~, outputInfo] = fileattrib(RESULT_ROOT);
INPUT_ROOT = inputInfo.Name;
RESULT_ROOT = outputInfo.Name;
if strcmpi(INPUT_ROOT, RESULT_ROOT)
    error('Use a separate output folder for motion correction.');
end

slices_per_vol = 20;      % number of z-slices per volume
clip_percentile = 98;     % percentile for per-frame clipping
max_shift       = 4;      % max allowed shift (pixels)
exclude_z       = 1;      % slice index to exclude from correlation QC

repo_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(repo_root, 'utility', 'NoRMCorre-master')));

D = dir(INPUT_ROOT);
subfolders = {D([D.isdir] & ~ismember({D.name}, {'.', '..'})).name};
if isempty(subfolders)
    error('Expected recording folders under %s.', INPUT_ROOT);
end
failures = 0;

for i = 1:numel(subfolders)
    subn = subfolders{i};
    inDir  = fullfile(INPUT_ROOT, subn);
    outDir = fullfile(RESULT_ROOT, subn);
    if strcmpi(inDir, RESULT_ROOT)
        continue;
    end
    movie_path = fullfile(outDir, [subn '_motion_corrected.mat']);
    metrics_path = fullfile(outDir, [subn '_motion_metrics.mat']);
    if isfile(movie_path) && isfile(metrics_path)
        fprintf('Skipping %s (movie and metrics exist)\n', subn);
        continue;
    end
    if ~isfolder(outDir)
        mkdir(outDir);
    end
    fprintf('Processing dataset: %s\n', subn);
    try
        % STEP 1: Load raw TIFF frames
        Yraw = load_tiff_folder(inDir);
        Yraw = im2single(Yraw);
        [H, W, T] = size(Yraw);

        % STEP 2: Preprocessing (2x2 spatial binning)
        Hb = floor(H / 2); Wb = floor(W / 2);
        Ypre = zeros(Hb, Wb, T, 'single');
        for t = 1:T
            I = imresize(Yraw(:, :, t), [Hb, Wb], 'bilinear');
            Ypre(:, :, t) = I;
        end
        clear Yraw;

        % STEP 3: Motion Correction
        Yf = Ypre; clear Ypre;
        if mod(T, slices_per_vol) ~= 0
            error('The frame count must be divisible by %d.', slices_per_vol);
        end
        nvol = T / slices_per_vol;
        Mpr    = zeros(size(Yf), 'single');
        shifts = zeros(nvol, slices_per_vol, 2);
        preCorr  = nan(nvol, slices_per_vol);
        postCorr = nan(nvol, slices_per_vol);

        opts = NoRMCorreSetParms('d1', size(Yf, 1), 'd2', size(Yf, 2), 'bin_width', 150, ...
                                 'max_shift', max_shift, 'iter', 1, 'correct_bidir', false);

        for z = 1:slices_per_vol
            slice_idx = z:slices_per_vol:T;
            slab = Yf(:, :, slice_idx);
            slab_clipped = slab;
            clip_val = prctile(slab_clipped(:), clip_percentile);
            if clip_val > 0
                slab_clipped(slab_clipped > clip_val) = clip_val;
                Yf_clipped = slab_clipped / clip_val;
            else
                Yf_clipped = slab_clipped;
            end
            nref = min(size(Yf_clipped, 3), max(10, round(0.2 * size(Yf_clipped, 3))));
            ref  = median(Yf_clipped(:, :, 1:nref), 3);

            [~, cc] = normcorre_batch(Yf_clipped, opts, ref);
            Mz = apply_shifts(slab, cc, opts);
            Mpr(:, :, slice_idx) = Mz;
            shifts(:, z, :) = cat(1, cc(:).shifts);
            if z ~= exclude_z
                preCorr(:, z)  = motion_metrics(slab, 5);
                postCorr(:, z) = motion_metrics(Mz, 5);
            end
        end

        % Summarize per-volume metrics
        medPre  = median(preCorr, 2, 'omitnan');
        medPost = median(postCorr, 2, 'omitnan');
        medX    = median(shifts(:, :, 1), 2, 'omitnan');
        medY    = median(shifts(:, :, 2), 2, 'omitnan');

        movie_temp = [tempname(outDir) '.partial.mat'];
        metrics_temp = [tempname(outDir) '.partial.mat'];
        save(movie_temp, 'Mpr', '-v7.3');
        save(metrics_temp, 'preCorr', 'postCorr', 'medPre', 'medPost', 'medX', 'medY', '-v7');
        movefile(movie_temp, movie_path, 'f');
        movefile(metrics_temp, metrics_path, 'f');

        fprintf('Completed dataset: %s\n', subn);
    catch ME
        failures = failures + 1;
        warning('Error processing %s: %s', subn, ME.message);
        continue;
    end
    clear Yf Mpr shifts preCorr postCorr medPre medPost medX medY;
end
fprintf('=== All new datasets processed! ===\n');

if failures > 0
    error('%d recording(s) failed motion correction. See the messages above.', failures);
end
end

function imgStack = load_tiff_folder(folderPath)
    F = dir(fullfile(folderPath, '*.tif'));
    base = folderPath;
    if isempty(F)
        D = dir(folderPath);
        for k = 1:numel(D)
            if D(k).isdir && ~startsWith(D(k).name, '.')
                C = dir(fullfile(folderPath, D(k).name, '*.tif'));
                if ~isempty(C)
                    F = C; base = fullfile(folderPath, D(k).name); break;
                end
            end
        end
    end
    if isempty(F)
        error('No TIFFs found in %s', folderPath);
    end
    [~, ord] = sort({F.name}); F = F(ord);
    info = imfinfo(fullfile(base, F(1).name));
    H = info.Height; W = info.Width; T = numel(F);
    imgStack = zeros(H, W, T, 'single');
    for t = 1:T
        imgStack(:, :, t) = im2single(imread(fullfile(base, F(t).name)));
    end
end
