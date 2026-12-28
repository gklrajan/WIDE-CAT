function brain_mask = select_and_visualize_mask(matfile_path, volume_size)
    % Select a single mask for the first slice, apply it to the entire volume,
    % and visualize the overlay on the first volume to verify.

    mat_obj = matfile(matfile_path, 'Writable', false);
    mat_vars = who(mat_obj);
    if ismember('Mpr', mat_vars)
        stack_var = 'Mpr';
    elseif ismember('stack', mat_vars)
        stack_var = 'stack';
    else
        error('Expected variable "Mpr" or "stack" in %s.', matfile_path);
    end
    [rows, cols, ~] = size(mat_obj, stack_var); % Get XY dimensions

    brain_mask = false(rows, cols, volume_size); % Initialize mask for one volume

    % Step 1: Compute a mean projection over the first volume for mask selection
    volume_mean = zeros(rows, cols, 'single');
    for i = 1:volume_size
        volume_mean = volume_mean + single(mat_obj.(stack_var)(:, :, i));
    end
    volume_mean = volume_mean / volume_size; % Compute mean projection

    imshow(volume_mean, []); % Display the mean projection
    title('Draw a broad mask (based on mean projection)');
    
    h = drawfreehand('Color', 'r'); % Draw a freehand mask
    single_mask = createMask(h); % Create the binary mask
    close;

    % Step 2: Apply the same mask to all slices in the volume
    for i = 1:volume_size
        brain_mask(:, :, i) = single_mask;
    end

    % Step 3: Visualize the RGB alpha-blended mask overlay across the volume
    montage_data = zeros(rows, cols, 3, volume_size);

    for i = 1:volume_size
        slice = mat_obj.(stack_var)(:, :, i); % Load slice from matfile
        montage_data(:, :, :, i) = overlay_mask(slice, brain_mask(:, :, i), [1 0 0]);
    end

    figure;
    montage(montage_data, 'Size', [NaN, min(10, volume_size)]);
    title('Mask Overlay on Volume');
end

function rgb_image = overlay_mask(input_image, mask, color)
    % Alpha-blend mask color onto the slice while preserving anatomy
    rgb_image = repmat(mat2gray(input_image), [1 1 3]); % Convert to RGB
    alpha = 0.35;
    for c = 1:3
        channel = rgb_image(:, :, c);
        channel(mask) = (1 - alpha) * channel(mask) + alpha * color(c);
        rgb_image(:, :, c) = channel;
    end
end