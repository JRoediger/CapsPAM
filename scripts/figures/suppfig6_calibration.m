% suppfig6_calibration.m  —  Supplementary Figure 6 (calibration) (WP-E; R1-3, R2-10)
%
% Calibration of the out-of-fold predicted probabilities of the primary model
% (train = 2, (cond|hemID), marginalizeRE = true), one panel per cohort:
% observed contraction frequency against mean predicted probability in ten
% equal-count bins, with 95% hemisphere-level cluster-bootstrap intervals per
% bin (the same procedure as every other interval in the paper, Methods 4.8),
% the identity line, and the fitted logistic recalibration line.  Insets give
% the difference between mean predicted probability and observed frequency
% (percentage points), calibration slope, Brier score and Brier skill score
% relative to the cohort base rate.  Point values reproduce Results 2.3.
% Log-odds are clipped at 1e-10 before the recalibration fit: the slope is
% converged for any bound <= 1e-8, whereas 1e-6 still moved intraop (0.967 vs
% 0.961), so the bound is chosen to be inert.
%
% Source: supp_ablation_preds_mre_shard2.mat, cells seg_PAM_postop /
% seg_PAM_intraop, .flat = (Code, hemID, cond, y, p), rows with observed y.
%
% Usage:  run setupPath; run scripts/suppfig6_calibration

clearvars; close all;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
S = load(fullfile(ckDir, 'supp_ablation_preds_mre_shard2.mat')); P = S.P;
NBIN = 10;
rng(42, 'twister'); B = 5000;                                              % bootstrap draws, seed as elsewhere
cols = struct('intraop', [0.20 0.35 0.55], 'postop', [0.75 0.45 0.15]);   % cohort palette, identical to Fig. 2 and Suppl. Figs 2, 3, 6
spec = {"seg_PAM_intraop", 0, "intraop", "Intraoperative cohort"; "seg_PAM_postop", 1, "postop", "Postoperative sub-cohort"};

figure('Color', 'w', 'Position', [100 100 460 900]);        % stacked: intraoperative (top), postoperative (bottom)
for k = 1:2
    F = P.(spec{k,1}).flat; F = F(F.cond == spec{k,2} & ~isnan(F.y), :);
    y = double(F.y); p = F.p; hem = F.hemID; n = numel(y);
    % metrics
    citl  = 100 * (mean(p) - mean(y));
    brier = mean((p - y).^2); bss = 1 - brier / mean((mean(y) - y).^2);
    eps0 = 1e-10; pc = min(max(p, eps0), 1 - eps0); lp = log(pc ./ (1 - pc));   % converged bound, see header
    g = fitglm(lp, y, 'linear', 'Distribution', 'binomial', 'Link', 'logit');
    slope = g.Coefficients.Estimate(2); icpt = g.Coefficients.Estimate(1);
    % equal-count bins by probability quantile; 95% CI per bin from the
    % hemisphere-level cluster bootstrap (Methods 4.8), not a per-row binomial
    % interval, because the rows within a bin share hemispheres
    pe = unique(quantile(p, linspace(0, 1, NBIN + 1))); pe(1) = -inf; pe(end) = inf;
    bi = discretize(p, pe); nbin = max(bi);
    mp = nan(nbin, 1); of = nan(nbin, 1); nb = nan(nbin, 1);
    for b = 1:nbin, m = bi == b; mp(b) = mean(p(m)); of(b) = mean(y(m)); nb(b) = sum(m); end
    hems = unique(hem); nH = numel(hems); rws = cell(nH, 1);
    for h = 1:nH, rws{h} = find(hem == hems(h)); end
    draws = randi(nH, B, nH); bs = nan(B, nbin);
    for i = 1:B
        r = vertcat(rws{draws(i, :)}); bir = discretize(p(r), pe); yr = y(r);
        for b = 1:nbin, m = bir == b; if any(m), bs(i, b) = mean(yr(m)); end; end
    end
    lo = prctile(bs, 2.5, 1)'; hi = prctile(bs, 97.5, 1)';
    subplot(2, 1, k); hold on; axis square;
    plot([0 1], [0 1], '--', 'Color', [0.54 0.53 0.51], 'LineWidth', 1);
    xx = linspace(0.005, 0.995, 200); yy = 1 ./ (1 + exp(-(icpt + slope * log(xx ./ (1 - xx)))));
    plot(xx, yy, '-', 'Color', cols.(spec{k,3}) * 0.6 + 0.4, 'LineWidth', 1.5);
    errorbar(mp, of, of - lo, hi - of, 'o', 'Color', cols.(spec{k,3}), 'MarkerFaceColor', cols.(spec{k,3}), 'MarkerSize', 6, 'LineWidth', 1.2, 'CapSize', 4);
    xlim([0 1]); ylim([0 1]); xticks(0:0.2:1); yticks(0:0.2:1);
    ylabel('Observed proportion of motor contractions');
    if k == 2, xlabel('Predicted probability of motor contraction'); end
    text(0.62, 0.05, sprintf('n = %d\nslope = %.2f\nintercept = %.2f\nBrier = %.3f\nskill = %.2f', n, slope, icpt, brier, bss), ...
        'VerticalAlignment', 'bottom', 'FontSize', 9, 'Color', [0.15 0.15 0.15], 'BackgroundColor', 'w', 'EdgeColor', [0.3 0.3 0.3], 'Margin', 4);
    grid on; set(gca, 'GridColor', [0.88 0.88 0.85], 'GridAlpha', 1, 'Box', 'off');
    fprintf('%s: n=%d, CITL %+.2f pp, slope %.3f, intercept %.3f, Brier %.4f, BSS %.3f\n', spec{k,3}, n, citl, slope, icpt, brier, bss);
end
outDir = fullfile(repoRoot, 'results', 'suppfig6_calibration'); if ~exist(outDir, 'dir'), mkdir(outDir); end
exportgraphics(gcf, fullfile(outDir, 'suppfig6_calibration.png'), 'Resolution', 200);
exportgraphics(gcf, fullfile(outDir, 'suppfig6_calibration.pdf'), 'ContentType', 'vector');
fprintf('Wrote %s\n', fullfile(outDir, 'suppfig6_calibration.png'));
