function hex_rois = segment_hexagonal_rois(matfile_path, mask, radius) %#ok<INUSD>
    % Generate hexagonal ROIs for each masked z-plane
    [~, ~, slices] = size(mask);
    hex_rois = cell(slices, 1);

    for z = 1:slices
        if ~any(mask(:, :, z), 'all')
            continue;
        end
        hex_rois{z} = create_hex_rois(mask(:, :, z), radius);
    end
end

function rois = create_hex_rois(mask, radius)
    % Create flat-top hexagonal lattice of circular ROIs for a single z-plane
    [rows, cols] = size(mask);
    [X, Y] = meshgrid(1:cols, 1:rows);
    rois = {};

    step_x = 1.5 * radius;
    step_y = sqrt(3) * radius;

    x_vals = 1:step_x:cols;
    for xi = 1:numel(x_vals)
        x = x_vals(xi);
        y_offset = mod(xi - 1, 2) * (step_y / 2);
        for y = (1 + y_offset):step_y:rows
            hex_mask = sqrt((X - x).^2 + (Y - y).^2) <= radius;
            if any(mask & hex_mask, 'all')
                rois{end + 1} = hex_mask; %#ok<AGROW>
            end
        end
    end
end