function [beta_tract, beta_pca_eff, tractCI, summary] = backproject_glme_cond(glme, coeff, cond_val)
% BACKPROJECT_GLME_COND  Simplifies a GLME at a given cond value, projects
%                        PCA coefficients back onto original tracts, and
%                        computes 95% CIs via the Delta Method.
%
% Syntax:
%   [beta_tract, beta_pca_eff, tractCI, summary] = backproject_glme_cond(glme, coeff, cond_val)
%
% Inputs:
%   glme      - Fitted GeneralizedLinearMixedModel object
%   coeff     - PCA loading matrix (nTracts x nComp), e.g. pcainfo.coeff(:,1:4)
%   cond_val  - Value for cond at which to evaluate the model (0 or 1)
%
% Outputs:
%   beta_tract   - Back-projected coefficients on original tracts (nTracts x 1)
%   beta_pca_eff - Effective PCA coefficients at given cond (nComp x 1)
%   tractCI      - nTracts x 2 matrix of [lower, upper] 95% CI per tract
%   summary      - Struct with all intermediate results
%
% Note on Delta Method:
%   beta_tract(j) = sum_k coeff(j,k) * [beta_PCk + cond * beta_cond:PCk]
%   This is linear in the fixed effects, so:
%     Var(beta_tract(j)) = w_j' * Cov(beta) * w_j
%   where w_j is the gradient vector w.r.t. all fixed-effect coefficients.
%
% Example:
%   [bt, bp, ci, s] = backproject_glme_cond(glme, pcainfo.coeff(:,1:4), 1);

    % ------------------------------------------------------------------
    % 0.  Setup
    % ------------------------------------------------------------------
    nComp   = size(coeff, 2);
    nTracts = size(coeff, 1);
    fe      = glme.Coefficients;
    Cov     = glme.CoefficientCovariance;   % nFE x nFE
    nFE     = height(fe);

    getB    = @(n) fe.Estimate(strcmp(fe.Name, n));
    getIdx  = @(n) find(strcmp(fe.Name, n));

    % ------------------------------------------------------------------
    % 1.  Effective PCA coefficients at cond = cond_val  (logit scale)
    % ------------------------------------------------------------------
    beta_pca_eff = zeros(nComp, 1);
    for k = 1:nComp
        beta_pca_eff(k) = getB(sprintf('PCAtract_%d', k)) + ...
                          cond_val * getB(sprintf('cond:PCAtract_%d', k));
    end

    % ------------------------------------------------------------------
    % 2.  Back-project onto original tracts
    %       beta_tract(j) = coeff(j,:) * beta_pca_eff
    % ------------------------------------------------------------------
    beta_tract = coeff * beta_pca_eff;   % nTracts x 1

    % ------------------------------------------------------------------
    % 3.  95% CI via Delta Method
    %
    %   For each tract j, build gradient vector w_j (1 x nFE):
    %     d(beta_tract(j)) / d(beta_PCk)       = coeff(j,k)
    %     d(beta_tract(j)) / d(beta_cond:PCk)  = cond_val * coeff(j,k)
    %     all other entries                    = 0
    % ------------------------------------------------------------------
    tractCI   = zeros(nTracts, 2);
    tract_SE  = zeros(nTracts, 1);

    for j = 1:nTracts
        w = zeros(1, nFE);
        for k = 1:nComp
            % Gradient w.r.t. beta_PCk
            idx_main  = getIdx(sprintf('PCAtract_%d', k));
            % Gradient w.r.t. beta_cond:PCk
            idx_inter = getIdx(sprintf('cond:PCAtract_%d', k));

            if ~isempty(idx_main)
                w(idx_main)  = coeff(j, k);
            end
            if ~isempty(idx_inter)
                w(idx_inter) = cond_val * coeff(j, k);
            end
        end

        var_j       = w * Cov * w';
        tract_SE(j) = sqrt(max(var_j, 0));   % clamp numerical noise
        tractCI(j,:) = [beta_tract(j) - 1.96 * tract_SE(j), ...
                        beta_tract(j) + 1.96 * tract_SE(j)];
    end

    % ------------------------------------------------------------------
    % 4.  Also compute effective intercept & amplitude (informational)
    % ------------------------------------------------------------------
    intercept_eff = getB('(Intercept)') + cond_val * getB('cond');
    amplitude_eff = getB('Amplitude')   + cond_val * getB('Amplitude:cond');

    % ------------------------------------------------------------------
    % 5.  Summary struct
    % ------------------------------------------------------------------
    summary.cond_val      = cond_val;
    summary.intercept     = intercept_eff;
    summary.amplitude     = amplitude_eff;
    summary.beta_pca_eff  = beta_pca_eff;
    summary.beta_tract    = beta_tract;
    summary.tractCI       = tractCI;
    summary.tract_SE      = tract_SE;

    % ------------------------------------------------------------------
    % 6.  Console output
    % ------------------------------------------------------------------
    fprintf('\n=== Back-projection at cond = %g ===\n', cond_val);
    fprintf('  Intercept (eff.) : %.4f\n', intercept_eff);
    fprintf('  Amplitude (eff.) : %.4f\n\n', amplitude_eff);
    fprintf('  Effective PCA coefficients:\n');
    for k = 1:nComp
        fprintf('    PC%d : %.4f\n', k, beta_pca_eff(k));
    end
    fprintf('\n  Back-projected tract coefficients (95%% CI):\n');
    fprintf('  %-10s  %10s  %10s  %10s\n', 'Tract', 'Estimate', 'CI lower', 'CI upper');
    fprintf('  %s\n', repmat('-', 1, 46));
    for j = 1:nTracts
        sig = '';
        if tractCI(j,1) > 0 || tractCI(j,2) < 0
            sig = '  *';   % CI does not include zero
        end
        fprintf('  Tract %2d    %10.4f  %10.4f  %10.4f%s\n', j, ...
                beta_tract(j), tractCI(j,1), tractCI(j,2), sig);
    end
    fprintf('  (* CI excludes zero)\n\n');

    % ------------------------------------------------------------------
    % 7.  Plot (Figure-4 style bar panel, delegated to plot_coef_panel)
    %
    %     Paper segment numbering: I = proximal / anteromedial → X = distal /
    %     posterolateral.  The raw loading-matrix order is reversed relative
    %     to the anatomical axis, so flipud is applied before plotting.
    % ------------------------------------------------------------------
    fig = figure('Color', 'w', ...
                 'Name', sprintf('Back-projected coefficients (cond = %g)', cond_val), ...
                 'NumberTitle', 'off', 'Position', [100 100 640 280]);
    ax = axes(fig);
    plot_coef_panel(ax, flipud(beta_tract), flipud(tractCI));
    ylabel(ax, 'Coefficient (logit)');
    xlabel(ax, 'PLIC segment  (anteromedial \rightarrow posterolateral)');
    title(ax, sprintf('Back-projected tract coefficients  (cond = %g)', cond_val), ...
          'FontWeight', 'bold');

end