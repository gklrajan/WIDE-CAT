function create_raster_plot(matfile_path, stim_slices, stim_duration)
    % Load full dF/F signals from MAT file
    mat_obj = matfile(matfile_path, 'Writable', false);
    mat_vars = who(mat_obj);
    if ismember('dff_signals', mat_vars)
        dff_signals = mat_obj.dff_signals;
    elseif ismember('dff', mat_vars)
        dff_signals = mat_obj.dff;
    else
        error('Expected variable "dff_signals" or "dff" in %s.', matfile_path);
    end

    % Assemble [num_volumes x total_rois] matrix across planes
    if isstruct(dff_signals)
        all_data = [];
        for z = 1:length(dff_signals)
            all_data = [all_data, dff_signals(z).data]; %#ok<AGROW> % Concatenate ROIs horizontally
        end
    else
        % 3D numeric array [num_slices, num_volumes, num_rois]
        all_data = reshape(permute(dff_signals, [2, 3, 1]), size(dff_signals, 2), []);
    end

    % Normalize signals safely for visualization
    min_val = min(all_data, [], 'all');
    max_val = max(all_data, [], 'all');
    denom = max_val - min_val;
    if ~isfinite(denom) || denom == 0
        normalized_signals = zeros(size(all_data));
    else
        normalized_signals = (all_data - min_val) ./ denom;
    end

    n_vols = size(normalized_signals, 1);

    % Extract unique stimulus onset volumes (OFF -> ON transitions)
    n_stim_vols = max(stim_slices(:, 2));
    stim_vol_on = false(n_stim_vols, 1);
    active_vols = unique(stim_slices(stim_slices(:, 4) == 1, 2));
    active_vols = active_vols(active_vols >= 1 & active_vols <= n_stim_vols);
    stim_vol_on(active_vols) = true;
    stim_onsets = find(stim_vol_on & [true; ~stim_vol_on(1:end-1)]);

    % Plot the raster on a volume-index X axis
    figure('Position', [100, 100, 1200, 600]); % Larger figure size for clarity
    imagesc(1:n_vols, 1:size(normalized_signals, 2), normalized_signals'); % Transpose to have ROIs on y-axis
    colormap('hot');
    cbar = colorbar;
    ylabel(cbar, 'Normalized Activity', 'FontSize', 12, 'FontWeight', 'bold');
    hold on;

    % Overlay stimulus shading in matching volume coordinates
    h_stim = [];
    for stim = stim_onsets'
        h_stim = fill([stim, stim + stim_duration, stim + stim_duration, stim], ...
             [0.5, 0.5, size(normalized_signals, 2) + 0.5, size(normalized_signals, 2) + 0.5], ...
             [0.5, 0.5, 0.5], 'EdgeColor', 'none', 'FaceAlpha', 0.2); % Gray shading
    end

    % Annotate
    xlabel('Time (volumes)', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('ROI Index', 'FontSize', 12, 'FontWeight', 'bold');
    title('Raster Plot of ROI Activity with Stimulus Times', 'FontSize', 14, 'FontWeight', 'bold');

    % Adjust axes
    ax = gca;
    ax.FontSize = 10;
    ax.XGrid = 'on';
    ax.YGrid = 'on';
    ax.GridColor = [0.5, 0.5, 0.5];
    ax.GridAlpha = 0.5;
    ax.Box = 'on';

    % Add legend for stimulus shading
    if ~isempty(h_stim)
        legend(h_stim, {'Stimulus Period'}, 'Location', 'northoutside', 'Orientation', 'horizontal');
    end
end