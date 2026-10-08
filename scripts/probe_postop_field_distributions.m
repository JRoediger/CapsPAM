% Diagnostic: why is homogeneous mean-field postop (COD 16.26%) well below the
% other VCMs (22.9-28.5%)? Checks for corruption/saturation vs. a distribution
% shape that the LINEAR segment-mean is vulnerable to.
clearvars; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
sets = {'homogeneous','supp_vta_fibermax_homog_postop.mat'; ...
        'synthseg',   'supp_vta_fibermax_synthseg_postop.mat'; ...
        'spm',        'supp_vta_fibermax_spm_postop_reextract.mat'};
F = struct();
for s = 1:3
    S = load(fullfile(repoRoot, sets{s,2}));
    fm = S.fiberMaxAll(353:528);
    ne = ~cellfun(@isempty, fm);
    v = cellfun(@(x) x(:), fm(ne), 'UniformOutput', false); v = vertcat(v{:});
    % per-segment linear mean = the actual model feature
    segmean = nan(176,10);
    for i = 1:176
        if isempty(fm{i}), continue; end
        segmean(i,:) = mean(fm{i}, 2)';
    end
    F.(sets{s,1}) = segmean;
    fprintf('%-12s n=%3d | max=%8.1f p99=%7.1f p50=%6.2f | skew=%5.2f mean/med=%4.2f | sat@1000=%5.2f%% zeros=%5.2f%%\n', ...
        sets{s,1}, sum(ne), max(v), prctile(v,99), median(v), skewness(v), mean(v)/median(v), ...
        100*mean(v>=999.9), 100*mean(v==0));
    % feature-level skew (what PCA actually sees)
    sm = segmean(~isnan(segmean(:,1)), :);
    fprintf('%-12s   feature (segment-mean) skew per seg: %s\n', '', num2str(skewness(sm),'%5.2f '));
    fprintf('%-12s   feature mean/median per seg        : %s\n', '', num2str(mean(sm)./median(sm),'%5.2f '));
end
% cross-VCM agreement on the actual features
fprintf('\nFeature correlation across VCMs (segment-mean, pooled over segments):\n');
nm = fieldnames(F);
for a = 1:3
    for b = a+1:3
        X = F.(nm{a}); Y = F.(nm{b});
        ok = ~isnan(X(:,1)) & ~isnan(Y(:,1));
        xv = X(ok,:); xv = xv(:);
        yv = Y(ok,:); yv = yv(:);
        fprintf('  %-12s vs %-12s r=%.4f (Spearman %.4f)\n', nm{a}, nm{b}, ...
            corr(xv, yv), corr(xv, yv, 'Type','Spearman'));
    end
end
% which trajectory is missing in the n=153 fits
fprintf('\nPer-trajectory NaN counts in the feature matrix:\n');
for s = 1:3
    X = F.(sets{s,1});
    fprintf('  %-12s trajectories with any NaN feature: %d\n', sets{s,1}, sum(any(isnan(X),2)));
end
