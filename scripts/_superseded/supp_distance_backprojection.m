% supp_distance_backprojection.m
%
% Back-projected segment coefficients for the distance-only model
% (10-segment Euclidean distance, PCA-4, (cond|hemID), train=2 -- same
% model as Section 3.5 of the WP-A/WP-G analysis summary), postop and
% intraop, mirroring what backproject_glme_cond.m already does for the
% real PAM model (run_all.m Section 5 / Fig 4 / Suppl Fig 5).
%
% Uses backproject_glme_cond_generic.m (prefix='PCAdist_') instead of
% backproject_glme_cond.m, whose 'PCAtract_' name is hardcoded --
% backproject_glme_cond.m itself is untouched.
%
% NOTE ON SIGN: for the real PAM model, a POSITIVE back-projected
% coefficient means "more activation in this segment -> higher predicted
% probability of a side effect" (activation is bad). For this distance
% model, the predictor is DISTANCE, not activation -- a POSITIVE
% coefficient here means "farther from this segment -> higher predicted
% probability," which is backwards from physiological intuition (farther
% should be safer). So the expected sign here is the OPPOSITE of the PAM
% model's: segments that matter should show NEGATIVE coefficients
% (closer = more risk). Read the signs accordingly, don't assume PAM's
% convention carries over unchanged.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

%% 1. Load the feature checkpoint (both cohorts, all 8 postop contacts, dist_1..10)
S = load(fullfile(repoRoot, 'supp_combined_full_masked_features.mat'), 'dataComb', 'ovComb', 'distSegCols');
dataComb = S.dataComb; ovComb = S.ovComb; distSegCols = S.distSegCols;
fprintf('Loaded: %d flat rows, %d trajectories.\n', height(dataComb), height(ovComb));

% Placeholder: run_looAnalysis.m unconditionally fits a secondary
% "intraop threshold -> postop threshold" baseline that needs
% overview.intraopthresh -- not needed for the back-projection this script
% produces (see supp_wpa_distance_to_plic_train2.m header for the real-vs-
% placeholder distinction). Manual-LOOCV scripts never hit this because
% they don't call run_looAnalysis; this one does, to get its final-refit
% glme/pcainfo outputs.
ovComb.intraopthresh = ovComb.ClinAny;

%% 2. Fit the distance-only model via run_looAnalysis (train=2, cond|hemID),
% capturing the FINAL full-data-refit glme + pcainfo (3rd/4th outputs) --
% this is the "for interpretation" model, same role as glme_post in run_all.m.
settingsBase.applypca = true;
settingsBase.ncomp    = 4;
settingsBase.threshintp    = true;
settingsBase.threshcorrect = true;
settingsBase.train = 2;
settingsBase.randomEffects = 'cond|hemID';
settingsBase.mdl.predictor = [{'Amplitude'}, arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false)];
s = definemdlfm(setfield(settingsBase, 'test', 0)); %#ok<SFLD>

wPAM_dist = table2array(dataComb(:, distSegCols));
[dOut, ovOut, glmeOut, pcaOut] = run_looAnalysis(dataComb, ovComb, s, wPAM_dist); %#ok<ASGLU>
fprintf('Final full-data model fit. PCA variance explained: %.1f%%\n', sum(pcaOut.explained(1:4)));

%% 3. Back-project, postop (cond=1) and intraop (cond=0)
% run_looAnalysis.m/definemdlfm.m hardcode the PCA term names to
% 'PCAtract_1'..'PCAtract_4' regardless of what settings.mdl.predictor
% says (here: dist_1..10) -- so the fitted model's coefficients really are
% named PCAtract_, and the original, already-validated
% backproject_glme_cond.m (used for the real PAM model) applies directly,
% no wrapper needed.
[bt_post, bp_post, ci_post, summary_post] = backproject_glme_cond(glmeOut, pcaOut.coeff, 1);
[bt_intra, bp_intra, ci_intra, summary_intra] = backproject_glme_cond(glmeOut, pcaOut.coeff, 0);

% CSTd segments are numbered distal(1)->proximal(10) in the raw loading
% order, same convention as the real model (run_all.m) -- flipud to the
% paper's anatomical order (I=proximal/anteromedial -> X=distal/posterolateral).
[~, peakSeg_post_raw]  = max(abs(bt_post));
[~, peakSeg_intra_raw] = max(abs(bt_intra));
romans = {'I','II','III','IV','V','VI','VII','VIII','IX','X'};
peakLabel = @(rawIdx) romans{11 - rawIdx};   % raw segment k -> anatomical position

fprintf('\nPostop  peak segment: CSTd_%d (%s), coefficient = %.4f [%.4f, %.4f]\n', ...
    peakSeg_post_raw, peakLabel(peakSeg_post_raw), bt_post(peakSeg_post_raw), ci_post(peakSeg_post_raw,1), ci_post(peakSeg_post_raw,2));
fprintf('Intraop peak segment: CSTd_%d (%s), coefficient = %.4f [%.4f, %.4f]\n', ...
    peakSeg_intra_raw, peakLabel(peakSeg_intra_raw), bt_intra(peakSeg_intra_raw), ci_intra(peakSeg_intra_raw,1), ci_intra(peakSeg_intra_raw,2));

%% 4. Fig-4-style panels
fig = figure('Color', 'w', 'Position', [100 100 900 320]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile(tl);
plot_coef_panel(ax1, flipud(bt_post), flipud(ci_post));
ylabel(ax1, 'Coefficient (logit)'); xlabel(ax1, 'PLIC segment (anteromedial \rightarrow posterolateral)');
title(ax1, 'Postop', 'FontWeight', 'bold');

ax2 = nexttile(tl);
plot_coef_panel(ax2, flipud(bt_intra), flipud(ci_intra));
ylabel(ax2, 'Coefficient (logit)'); xlabel(ax2, 'PLIC segment (anteromedial \rightarrow posterolateral)');
title(ax2, 'Intraop', 'FontWeight', 'bold');

exportgraphics(fig, fullfile(repoRoot, 'supp_distance_backprojection.pdf'), 'ContentType', 'vector');
fprintf('Saved supp_distance_backprojection.pdf\n');

save(fullfile(repoRoot, 'supp_distance_backprojection_results.mat'), ...
    'bt_post', 'ci_post', 'summary_post', 'bt_intra', 'ci_intra', 'summary_intra', 'pcaOut', 'romans');
fprintf('Saved supp_distance_backprojection_results.mat\n');
