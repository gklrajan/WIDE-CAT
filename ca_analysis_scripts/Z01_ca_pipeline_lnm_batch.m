function Z01_ca_pipeline_lnm_batch(result_root, mask_root)
%% Batch Calcium Signal Extraction for WIDE-CAT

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

% result_root contains one folder per deconvolved recording.
% An optional mask_root contains one corresponding <recording>/dfF folder
% with existing brain_mask.mat and bg_mask.mat files.
narginchk(1, 2);
if nargin < 2
    mask_root = '';
end
if ~isfolder(result_root)
    error('Input folder does not exist: %s', result_root);
end
planes = 20;
stim_start = 26;
stim_repeat = 25;
stim_duration = 5;
slice_acquisition_time = 0.030;
roi_radius = 7;

entries = dir(result_root);
recordings = {entries([entries.isdir] & ~ismember({entries.name}, {'.', '..'})).name};
if isempty(recordings)
    error('Expected recording folders under %s.', result_root);
end

for i = 1:numel(recordings)
    recording = recordings{i};
    recording_dir = fullfile(result_root, recording);
    output = fullfile(recording_dir, 'dfF');
    if isfile(fullfile(output, 'roi_signals_corrected.mat')) && ...
            isfile(fullfile(output, 'hex_rois.mat')) && ...
            isfile(fullfile(output, 'brain_mask.mat')) && ...
            isfile(fullfile(output, 'bg_mask.mat')) && ...
            isfile(fullfile(output, 'stim_slices.mat')) && ...
            isfile(fullfile(output, 'mean_volume.mat'))
        fprintf('Skipping %s (voxel extraction exists)\n', recording);
        continue;
    end

    files = dir(fullfile(recording_dir, '*_rl_deconvolved.mat'));
    if numel(files) ~= 1
        error('Expected one deconvolved movie in %s.', recording_dir);
    end
    movie_file = fullfile(files(1).folder, files(1).name);
    movie = matfile(movie_file, 'Writable', false);
    [height, width, frames] = size(movie, 'Mpr');
    if mod(frames, planes) ~= 0
        error('Movie frame count is not divisible by %d: %s', planes, movie_file);
    end
    mean_vol = mean(movie.Mpr(:, :, 1:planes), 3);
    if isempty(mask_root)
        bg_mask = draw_mask(mean_vol, 'Draw background ROI');
        mask2d = draw_mask(mean_vol, 'Draw brain ROI');
        brain_mask = repmat(mask2d, [1, 1, planes]);
    else
        source = fullfile(mask_root, recording, 'dfF');
        bg = load(fullfile(source, 'bg_mask.mat'), 'bg_mask');
        brain = load(fullfile(source, 'brain_mask.mat'), 'brain_mask');
        bg_mask = logical(bg.bg_mask);
        brain_mask = logical(brain.brain_mask);
    end
    if ~isequal(size(bg_mask), [height, width]) || ...
            ~isequal(size(brain_mask), [height, width, planes]) || ...
            ~any(bg_mask(:)) || ~any(brain_mask(:)) || ...
            any(brain_mask ~= brain_mask(:, :, 1), 'all')
        error('Invalid background or shared-plane brain mask for %s.', recording);
    end

    stim_periods_per_slice = compute_stim_timing(frames / planes, ...
        stim_start, stim_repeat, stim_duration, planes, slice_acquisition_time);
    hex_rois = segment_hexagonal_rois(movie_file, brain_mask, roi_radius);
    roi_signals = extract_roi_signals_parallel(movie_file, hex_rois, planes);
    bg_signal = extract_bg_signal(movie_file, bg_mask, planes);
    roi_signals_corrected = subtract_background_from_signals(roi_signals, bg_signal);

    if ~isfolder(output)
        mkdir(output);
    end
    save(fullfile(output, 'mean_volume.mat'), 'mean_vol', '-v7');
    save(fullfile(output, 'bg_mask.mat'), 'bg_mask', '-v7');
    save(fullfile(output, 'brain_mask.mat'), 'brain_mask', '-v7');
    save(fullfile(output, 'stim_slices.mat'), 'stim_periods_per_slice', '-v7');
    save(fullfile(output, 'hex_rois.mat'), 'hex_rois', '-v7.3');
    temporary_file = [tempname(output) '.partial.mat'];
    save(temporary_file, 'roi_signals_corrected', 'bg_signal', '-v7');
    movefile(temporary_file, fullfile(output, 'roi_signals_corrected.mat'), 'f');
end
end

function mask = draw_mask(projection, instruction)
    frame = figure;
    imshow(projection, []);
    title(instruction);
    region = drawfreehand('Color', 'c');
    mask = createMask(region);
    close(frame);
end
