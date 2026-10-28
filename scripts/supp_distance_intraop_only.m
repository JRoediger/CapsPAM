% supp_distance_intraop_only.m
%
% Distance model, train=1/test=1: "same-condition, intraop-only" LOOCV --
% train exclusively on other patients' intraop rows (train=1 excludes
% cond==1/postop from training entirely), evaluate on held-out patients'
% intraop rows (test=1 selects cond==0/intraop as the test condition). No
% postop data touched at all. Mirrors the "same-condition training"
% sensitivity analysis already established for the PAM model (WP-B/WP-D
% analysis, Section 2.4/2.5 -- validated there against Suppl. Table 2:
% Intraop-only AUC 0.946/COD 30.8%/MAE 0.83, published 0.946/30.8/0.835).
%
% No random effects: with train=1, training data has NO cond variation
% (cond is constant = 0 throughout), so (cond|hemID) is not estimable --
% definemdlfm.m already correctly drops the cond* fixed-effect prefix for
% this reason. randomEffects is 'cond|hemID', which definemdlfm reduces to
% (1|hemID) here because this is a single-cohort (intraop-only) fit.
%
% Ranking (topBottomAccuracy_new) is skipped: that metric needs postop
% directional contacts (2-7), which don't exist in an intraop-only run --
% mdl_stats.m's own directional-accuracy section is gated on
% settings.test==0 for the same reason and returns NaN here.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

S = load(fullfile(repoRoot, 'supp_combined_full_masked_features.mat'), 'dataComb', 'ovComb', 'distSegCols');
dataComb = S.dataComb; ovComb = S.ovComb; distSegCols = S.distSegCols;
ovComb.intraopthresh = ovComb.ClinAny;   % placeholder, see supp_distance_backprojection.m header

settingsBase.applypca = true;
settingsBase.ncomp    = 4;
settingsBase.threshintp    = true;
settingsBase.threshcorrect = true;
settingsBase.train = 1;
settingsBase.randomEffects = 'cond|hemID';   % primary model; definemdlfm degrades this to (1|hemID)
% on single-cohort runs, where cond has no within-cluster contrast.
settingsBase.mdl.predictor = [{'Amplitude'}, arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false)];

s = definemdlfm(setfield(settingsBase, 'test', 1)); %#ok<SFLD>
fprintf('Formula: %s\n', s.fm);

wPAM_dist = table2array(dataComb(:, distSegCols));
[dOut, ovOut, glmeOut, pcaOut] = run_looAnalysis(dataComb, ovComb, s, wPAM_dist); %#ok<ASGLU>
[statsOut, ~, ovOut] = mdl_stats(dOut, ovOut, s);

fprintf('\n=== Distance model, train=1/test=1 (same-condition, intraop-only) ===\n');
fprintf('AUC : %.3f\n', statsOut.AUC);
fprintf('COD : %.1f%%\n', statsOut.R2 * 100);
fprintf('MAE : %.2f mA\n', statsOut.MAE);
fprintf('n trajectories: %d\n', statsOut.n);
fprintf('\n[for comparison -- distance, train=2 (pooled), intraop test: AUC 0.958/COD 39.2%%/MAE 0.75mA]\n');
fprintf('[for comparison -- PAM, train=1/test=1, Suppl Table 2 anchor: AUC 0.946/COD 30.8%%/MAE 0.83mA]\n');

save(fullfile(repoRoot, 'supp_distance_intraop_only_results.mat'), 'statsOut', 'ovOut');
fprintf('\nSaved supp_distance_intraop_only_results.mat\n');
