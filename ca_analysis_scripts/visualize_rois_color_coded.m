function visualize_rois_color_coded(matfile_path, roi_signals, hex_rois, plane_idx, stim_periods)
    % Efficiently visualize ROI masks color-coded by activity (STD-based)
    
    % Load stack plane from matfile
    mat_obj = matfile(matfile_path, 'Writable', false);
    mat_vars = who(mat_obj);
    if ismember('Mpr', mat_vars)
        stack_var = 'Mpr';
    elseif ismember('stack', mat_vars)
        stack_var = 'stack';
    else
        error('Expected variable "Mpr" or "stack" in %s.', matfile_path);
    end
    plane_image = mat_obj.(stack_var)(:, :, plane_idx); % Load only selected plane
    
    % Extract ROI signals and calculate STD for the selected plane
    data = roi_signals(plane_idx).data; % ROI signals for the plane
    rois = hex_rois{plane_idx, 1}; % ROI masks for the plane
    std_values = std(data, 0, 1, 'omitnan'); % STD of each ROI's signal

    % Normalize STD values safely to a [0, 1] range for colormap
    min_std = min(std_values, [], 'omitnan');
    max_std = max(std_values, [], 'omitnan');
    std_range = max_std - min_std;
    if isfinite(std_range) && std_range > 0
        normalized_std = (std_values - min_std) / std_range;
    else
        normalized_std = zeros(size(std_values));
    end
    normalized_std(~isfinite(normalized_std)) = 0;
    cmap = jet(256); % Use a colormap (e.g., jet)

    % Display the brain slice as truecolor RGB so colormap(cmap) does not recolor the background
    figure;
    imshow(repmat(mat2gray(plane_image), [1 1 3])); % Show the brain image for this plane
    hold on;

    % Overlay each ROI with color based on its STD
    for roi_idx = 1:length(rois)
        roi_mask = rois{1, roi_idx}; % Adjust for structured ROIs
        boundary = bwboundaries(roi_mask);
        color_idx = min(size(cmap, 1), max(1, round(normalized_std(roi_idx) * 255) + 1)); % Map to colormap index
        color = cmap(color_idx, :); % Get color from colormap

        for k = 1:length(boundary)
            plot(boundary{k}(:, 2), boundary{k}(:, 1), 'Color', color, 'LineWidth', 1.5);
        end
    end

    hold off;
    title(sprintf('Color-Coded ROIs for Plane %d (Activity: STD)', plane_idx));
    colormap(cmap); % Add the colormap
    cbar = colorbar;
    ylabel(cbar, 'Normalized ROI Activity (STD)', 'FontSize', 12, 'FontWeight', 'bold');
end