function [beta_tract, beta_pca_eff, tractCI, summary] = backproject_glme_cond_generic(glme, coeff, cond_val, prefix)
% BACKPROJECT_GLME_COND_GENERIC  Same computation as backproject_glme_cond.m
% (simplify a GLME at a given cond value, project PCA coefficients back onto
% the original 10 segments, 95% CI via the Delta Method), generalized to an
% arbitrary PCA-term name prefix instead of the hardcoded 'PCAtract_' --
% needed for the distance model, whose PCA columns are named 'PCAdist_'.
% backproject_glme_cond.m itself is untouched (still used for the real PAM
% model's Fig 4 / Suppl Fig 5 back-projection).
%
% Syntax:
%   [beta_tract, beta_pca_eff, tractCI, summary] = backproject_glme_cond_generic(glme, coeff, cond_val, prefix)
%
% Inputs:
%   glme      - Fitted GeneralizedLinearMixedModel object
%   coeff     - PCA loading matrix (nSeg x nComp), e.g. pcainfo.coeff(:,1:4)
%   cond_val  - Value for cond at which to evaluate the model (0 or 1)
%   prefix    - PCA term name prefix, e.g. 'PCAdist_' (terms are
%               '<prefix>1'..'<prefix>nComp' and 'cond:<prefix>1' etc.)
%
% Outputs: identical to backproject_glme_cond.m (beta_tract, beta_pca_eff,
% tractCI, summary). No plot is produced (console table only) -- call
% plot_coef_panel.m directly on flipud(beta_tract)/flipud(tractCI) for the
% Fig-4-style panel, same as backproject_glme_cond.m does internally.

nComp   = size(coeff, 2);
nTracts = size(coeff, 1);
fe      = glme.Coefficients;
Cov     = glme.CoefficientCovariance;
nFE     = height(fe);

getB   = @(n) fe.Estimate(strcmp(fe.Name, n));
getIdx = @(n) find(strcmp(fe.Name, n));

beta_pca_eff = zeros(nComp, 1);
for k = 1:nComp
    beta_pca_eff(k) = getB(sprintf('%s%d', prefix, k)) + ...
                      cond_val * getB(sprintf('cond:%s%d', prefix, k));
end

beta_tract = coeff * beta_pca_eff;

tractCI  = zeros(nTracts, 2);
tract_SE = zeros(nTracts, 1);
for j = 1:nTracts
    w = zeros(1, nFE);
    for k = 1:nComp
        idx_main  = getIdx(sprintf('%s%d', prefix, k));
        idx_inter = getIdx(sprintf('cond:%s%d', prefix, k));
        if ~isempty(idx_main),  w(idx_main)  = coeff(j, k); end
        if ~isempty(idx_inter), w(idx_inter) = cond_val * coeff(j, k); end
    end
    var_j = w * Cov * w';
    tract_SE(j) = sqrt(max(var_j, 0));
    tractCI(j,:) = [beta_tract(j) - 1.96*tract_SE(j), beta_tract(j) + 1.96*tract_SE(j)];
end

intercept_eff = getB('(Intercept)') + cond_val * getB('cond');
amplitude_eff = getB('Amplitude')   + cond_val * getB('Amplitude:cond');

summary.cond_val     = cond_val;
summary.intercept    = intercept_eff;
summary.amplitude    = amplitude_eff;
summary.beta_pca_eff = beta_pca_eff;
summary.beta_tract   = beta_tract;
summary.tractCI      = tractCI;
summary.tract_SE     = tract_SE;

fprintf('\n=== Back-projection (%s) at cond = %g ===\n', prefix, cond_val);
fprintf('  Intercept (eff.) : %.4f\n', intercept_eff);
fprintf('  Amplitude (eff.) : %.4f\n\n', amplitude_eff);
fprintf('  Effective PCA coefficients:\n');
for k = 1:nComp
    fprintf('    PC%d : %.4f\n', k, beta_pca_eff(k));
end
fprintf('\n  Back-projected segment coefficients (95%% CI):\n');
fprintf('  %-10s  %10s  %10s  %10s\n', 'Segment', 'Estimate', 'CI lower', 'CI upper');
fprintf('  %s\n', repmat('-', 1, 46));
for j = 1:nTracts
    sig = '';
    if tractCI(j,1) > 0 || tractCI(j,2) < 0
        sig = '  *';
    end
    fprintf('  CSTd_%-2d     %10.4f  %10.4f  %10.4f%s\n', j, ...
            beta_tract(j), tractCI(j,1), tractCI(j,2), sig);
end
fprintf('  (* CI excludes zero)\n\n');
end
