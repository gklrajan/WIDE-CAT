function [corr_sust, corr_onset, b_sust, b_onset, R2] = analyze_block(dff_block, sust_reg, onset_reg)
    n = size(dff_block,1);
    nR = size(dff_block,2);
    corr_sust = zeros(nR,1);
    corr_onset = zeros(nR,1);
    b_sust = zeros(nR,1);
    b_onset = zeros(nR,1);
    R2 = zeros(nR,1);

    for r = 1:nR
        y = dff_block(:,r);
        valid = isfinite(y) & isfinite(sust_reg) & isfinite(onset_reg);
        if sum(valid) < 3
            b_sust(r) = NaN;
            b_onset(r) = NaN;
            corr_sust(r) = NaN;
            corr_onset(r) = NaN;
            R2(r) = NaN;
            continue;
        end
        yv = y(valid);
        X = [sust_reg(valid), onset_reg(valid), ones(sum(valid),1)];
        b = X \ yv;
        y_hat = X*b;

        b_sust(r) = b(1);
        b_onset(r) = b(2);
        corr_sust(r) = corr(y, sust_reg, 'rows','complete');
        corr_onset(r) = corr(y, onset_reg, 'rows','complete');

        SStot = sum( (yv - mean(yv)).^2 );
        SSres = sum( (yv - y_hat).^2 );
        if SStot > 0
            R2(r) = 1 - SSres/SStot;
        else
            R2(r) = NaN;
        end
    end
end