%% Function: Apply Wavelet-Based Denoising
function filtered_stack = apply_wavelet_denoising(mat_obj, rows, cols, total_slices)
    wavelet_type = 'db4';
    denoise_level = 3;
    alpha = 3; % Birge-Massart sparsity parameter in (2.5, 10) for 'penalhi'
    filtered_stack = zeros(rows, cols, total_slices, 'single');

    parfor i = 1:total_slices
        slice = mat_obj.stack(:,:,i);

        % Wavelet decomposition
        [C, S] = wavedec2(slice, denoise_level, wavelet_type);

        % Compute level-dependent thresholds (3 x denoise_level matrix for H, V, D)
        threshold = wthrmngr('dw2ddenoLVL', 'penalhi', C, S, alpha);

        % Soft-threshold detail sub-bands and reconstruct
        filtered_stack(:,:,i) = single(wdencmp('lvd', C, S, wavelet_type, denoise_level, threshold, 's'));
    end
end