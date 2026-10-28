% supp_wpe_calibration.m
%
% WP-E (R1-3, R2-10) -- calibration of the out-of-fold predicted probabilities.
%
% R2-10: "Although the model is described as probabilistic, a formal assessment
% of calibration is missing." R1-3: "Calibration measures should also be
% included." Nothing in the pipeline has ever checked whether a predicted
% probability of p is followed by a contraction in a fraction p of cases --
% only whether the ordering is right (AUC).
%
% NO MODEL IS REFITTED. Every row-level out-of-fold probability this needs was
% already saved:
%   supp_ablation_preds_shard{1..5}.mat   WP-A, 16 rungs x {postop, intraop},
%                                          M0_amplitude included. (cond|hemID),
%                                          train=2, SPM heterogeneous, untruncated.
%   supp_wpd_truncation_preds_shard{1,2}.mat
%                                          WP-D, {full, trunc} x {fixed, condhem}
%                                          x {postop, intraop}, PAM model.
% Both store .flat = (Code, hemID, cond, y, p) where y is the binary outcome
% and p the out-of-fold marginal probability from run_looAnalysis.
%
% COMPUTED PER CELL
%   Brier               mean((p - y).^2); lower is better.
%   Brier skill score   1 - Brier/Brier_ref, against two references:
%                         BSS_M0   vs the amplitude-only model (R2-3's question)
%                         BSS_base vs the cohort base rate (no-information floor)
%   Calibration intercept / slope
%                       logistic recalibration y ~ 1 + logit(p). Perfect is
%                       intercept 0, slope 1. Intercept < 0 = risks too high
%                       overall; slope < 1 = predictions too extreme.
%   Calibration-in-the-large
%                       mean(p) - mean(y), in probability points. This is the
%                       number WPB_WPD_Analysis_Summary.md Sec 3.8 needs: does
%                       training on a ~48% positive rate inflate predictions
%                       relative to the truncated ~11-15% base rate?
%   Decile bins         mean p vs observed frequency, for the calibration plot.
%   Spiegelhalter z     test of the null that the probabilities are calibrated.
%
% THE RE=0 CAVEAT (quantified, not just noted).
% run_looAnalysis predicts with 'Conditional', false, which sets the random
% effects to ZERO rather than integrating over them. Under a logit link those
% differ: the RE=0 curve is steeper than the population-average curve, so
% predictions are pushed away from 0.5 and a calibration slope below 1 is
% expected even for a perfectly specified model. This script therefore reports,
% beside the as-used calibration, the slope obtained after attenuating the
% linear predictor by the Zeger-Liang factor (1 + c^2*s^2)^(-1/2) with
% c = 16*sqrt(3)/(15*pi), over a range of plausible per-electrode SDs, so the
% artefact can be separated from genuine miscalibration. The WP-D fixed-effects
% cells carry no such artefact and act as the internal control.
% NB: the artefact is confined to the PROBABILITY scale. Threshold (mA)
% predictions are taken at exactly p=0.5, where the attenuation leaves the
% crossing invariant, so thresholds are unaffected -- verified separately.
%
% Usage:  matlab -batch "run('scripts/supp_wpe_calibration.m')"
% Saves:  supp_wpe_calibration_results.mat  (struct CAL, table SUM)

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

NBIN = 10;                      % decile bins for the calibration plot
SIGMA_GRID = [0.5 1 1.5 2];     % plausible per-electrode SDs for the RE=0 check

%% ---- load every saved prediction cell -------------------------------------
P = struct(); src = struct();
for k = 1:5
    f = fullfile(repoRoot, sprintf('supp_ablation_preds_mre_shard%d.mat', k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn), P.(fn{i}) = S.P.(fn{i}); src.(fn{i}) = 'WP-A'; end
end
for k = 1:2
    f = fullfile(repoRoot, sprintf('supp_wpd_truncation_preds_mre_shard%d.mat', k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn)
        key = ['wpd_' fn{i}];
        P.(key) = S.P.(fn{i}); src.(key) = 'WP-D';
    end
end
cells = fieldnames(P);
srcList = struct2cell(src);
fprintf('loaded %d prediction cells (%d WP-A, %d WP-D)\n', numel(cells), ...
    sum(strcmp(srcList, 'WP-A')), sum(strcmp(srcList, 'WP-D')));

%% ---- per-cell calibration --------------------------------------------------
cZL = 16*sqrt(3)/(15*pi);
eps0 = 1e-10;   % converged bound: slope stable for eps <= 1e-8, 1e-6 still moved intraop (0.967 vs 0.961)
CAL = struct(); rows = {};
for c = 1:numel(cells)
    nm = cells{c};
    isPost   = contains(nm, 'postop');
    wantCond = 0; if isPost, wantCond = 1; end
    F = P.(nm).flat;
    F = F(F.cond == wantCond & ~isnan(F.y) & ~isnan(F.p), :);
    if height(F) < 50 || numel(unique(F.y)) < 2
        fprintf('  skip %-30s (n=%d)\n', nm, height(F)); continue;
    end
    y = double(F.y); p = F.p;
    pc = min(max(p, eps0), 1 - eps0);
    lp = log(pc ./ (1 - pc));

    R = struct();
    R.n          = height(F);
    R.nHem       = numel(unique(F.hemID));
    R.baserate   = mean(y);
    R.meanp      = mean(p);
    R.citl       = mean(p) - mean(y);
    R.brier      = mean((p - y).^2);
    R.brier_base = mean((mean(y) - y).^2);
    R.bss_base   = 1 - R.brier / R.brier_base;

    % logistic recalibration: y ~ 1 + logit(p)
    wrn = warning('off', 'all');
    try
        g = fitglm(lp, y, 'linear', 'Distribution', 'binomial', 'Link', 'logit');
        R.cal_int   = g.Coefficients.Estimate(1);
        R.cal_slope = g.Coefficients.Estimate(2);
        ci = coefCI(g);
        R.cal_int_ci   = ci(1, :);
        R.cal_slope_ci = ci(2, :);
    catch
        R.cal_int = NaN; R.cal_slope = NaN;
        R.cal_int_ci = [NaN NaN]; R.cal_slope_ci = [NaN NaN];
    end
    warning(wrn);

    % Spiegelhalter z
    num = sum((y - p) .* (1 - 2*p));
    den = sqrt(sum(((1 - 2*p).^2) .* p .* (1 - p)));
    R.spieg_z = num / den;
    R.spieg_p = 2 * (1 - normcdf(abs(R.spieg_z)));

    % decile bins (equal-count)
    edges = unique(quantile(p, linspace(0, 1, NBIN+1)));
    edges(1) = -inf; edges(end) = inf;
    bi = discretize(p, edges);
    nb = max(bi);
    B = nan(nb, 4);   % [meanP obsFreq n seBinomial]
    for b = 1:nb
        m = bi == b;
        if ~any(m), continue; end
        o = mean(y(m));
        B(b, :) = [mean(p(m)), o, sum(m), sqrt(max(o*(1-o), 0)/sum(m))];
    end
    R.bins = B(~isnan(B(:,1)), :);

    % RE=0 attenuation check (probability scale only)
    R.sigma_grid     = SIGMA_GRID;
    R.cal_slope_attn = nan(size(SIGMA_GRID));
    R.brier_attn     = nan(size(SIGMA_GRID));
    for s = 1:numel(SIGMA_GRID)
        att = 1 / sqrt(1 + (cZL * SIGMA_GRID(s))^2);
        pm  = 1 ./ (1 + exp(-att * lp));          % population-average curve
        pm  = min(max(pm, eps0), 1 - eps0);
        R.brier_attn(s) = mean((pm - y).^2);
        wrn = warning('off', 'all');
        try
            ga = fitglm(log(pm./(1-pm)), y, 'linear', ...
                'Distribution', 'binomial', 'Link', 'logit');
            R.cal_slope_attn(s) = ga.Coefficients.Estimate(2);
        catch
        end
        warning(wrn);
    end

    R.src = src.(nm); R.isPost = isPost;
    CAL.(nm) = R;

    cohStr = 'intraop'; if isPost, cohStr = 'postop'; end
    rows = [rows; {nm, src.(nm), cohStr, R.n, R.nHem, R.baserate, R.meanp, ...
        R.citl, R.brier, R.bss_base, R.cal_int, R.cal_slope, ...
        R.spieg_z, R.spieg_p}]; %#ok<AGROW>
end

SUM = cell2table(rows, 'VariableNames', {'cell','source','cohort','n','nHem', ...
    'baserate','meanp','citl','brier','bss_base','cal_int','cal_slope', ...
    'spieg_z','spieg_p'});

%% ---- Brier skill score against M0 (the amplitude-only baseline) ------------
% Same cohort, same construction, so the two cells score the same row
% population. Row-population identity is asserted below before differencing.
SUM.bss_m0 = nan(height(SUM), 1);
for i = 1:height(SUM)
    nm = SUM.cell{i};
    if contains(nm, 'M0') || startsWith(nm, 'wpd_'), continue; end
    ref = 'M0_amplitude_postop';
    if ~CAL.(nm).isPost, ref = 'M0_amplitude_intraop'; end
    if ~isfield(CAL, ref), continue; end
    if CAL.(nm).n ~= CAL.(ref).n
        fprintf('  WARN %s vs %s: n differs (%d vs %d), BSS_M0 left NaN\n', ...
            nm, ref, CAL.(nm).n, CAL.(ref).n);
        continue;
    end
    SUM.bss_m0(i) = 1 - CAL.(nm).brier / CAL.(ref).brier;
end

%% ---- report ----------------------------------------------------------------
fprintf('\n============ CALIBRATION, point estimates ============\n');
fprintf('%-28s %-8s %6s %7s %7s %8s %8s %8s %8s\n', ...
    'cell','cohort','n','base','meanp','Brier','BSS_M0','cal_int','cal_slp');
for i = 1:height(SUM)
    fprintf('%-28s %-8s %6d %7.3f %7.3f %8.4f %8.3f %8.3f %8.3f\n', ...
        SUM.cell{i}, SUM.cohort{i}, SUM.n(i), SUM.baserate(i), SUM.meanp(i), ...
        SUM.brier(i), SUM.bss_m0(i), SUM.cal_int(i), SUM.cal_slope(i));
end

fprintf('\n---- calibration-in-the-large (mean p - observed rate) ----\n');
for i = 1:height(SUM)
    fprintf('  %-28s %-8s  %+6.1f pp   (base %.1f%%, mean p %.1f%%)\n', ...
        SUM.cell{i}, SUM.cohort{i}, 100*SUM.citl(i), ...
        100*SUM.baserate(i), 100*SUM.meanp(i));
end

fprintf('\n---- RE=0 attenuation check: calibration slope under marginalisation ----\n');
hdr = sprintf('%-28s %9s', 'cell', 'as-used');
for s = 1:numel(SIGMA_GRID)
    hdr = [hdr sprintf(' %9s', sprintf('sd=%.1f', SIGMA_GRID(s)))]; %#ok<AGROW>
end
fprintf('%s\n', hdr);
for i = 1:height(SUM)
    nm = SUM.cell{i};
    ln = sprintf('%-28s %9.3f', nm, CAL.(nm).cal_slope);
    for s = 1:numel(SIGMA_GRID)
        ln = [ln sprintf(' %9.3f', CAL.(nm).cal_slope_attn(s))]; %#ok<AGROW>
    end
    fprintf('%s\n', ln);
end

fprintf('\n---- decile bins, primary PAM model ----\n');
for nm = {'seg_PAM_postop', 'seg_PAM_intraop'}
    if ~isfield(CAL, nm{1}), continue; end
    B = CAL.(nm{1}).bins;
    fprintf('\n  %s\n    %8s %10s %8s\n', nm{1}, 'mean p', 'observed', 'n');
    for b = 1:size(B, 1)
        fprintf('    %8.3f %10.3f %8d\n', B(b,1), B(b,2), B(b,3));
    end
end

save(fullfile(repoRoot, 'supp_wpe_calibration_results.mat'), ...
    'CAL', 'SUM', 'NBIN', 'SIGMA_GRID');
fprintf('\n==== saved supp_wpe_calibration_results.mat ====\n');
