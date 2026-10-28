% supp_distance_intraop_only_tipcorrected.m
%
% Same as supp_distance_intraop_only.m (distance model, train=1/test=1,
% same-condition intraop-only LOOCV, no random effects), but using the
% tip-corrected intraop contact centroid (0.5mm proximal from the physical
% tip, along the Tip-Tail trajectory axis, to land on the 1mm contact's
% center rather than its distal tip) -- see
% supp_distance_tip_correction_features.m for the correction itself.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

S = load(fullfile(repoRoot, 'supp_distance_tipcorrected_features.mat'), 'dataComb', 'ovComb', 'distSegCols');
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

fprintf('\n=== Distance model (TIP-CORRECTED), train=1/test=1 (same-condition, intraop-only) ===\n');
fprintf('AUC : %.3f\n', statsOut.AUC);
fprintf('COD : %.1f%%\n', statsOut.R2 * 100);
fprintf('MAE : %.2f mA\n', statsOut.MAE);
fprintf('n trajectories: %d\n', statsOut.n);
fprintf('\n[for comparison -- uncorrected (tip), train=1/test=1: AUC 0.957/COD 39.7%%/MAE 0.75mA, n=329]\n');

save(fullfile(repoRoot, 'supp_distance_intraop_only_tipcorrected_results.mat'), 'statsOut', 'ovOut');
fprintf('\nSaved supp_distance_intraop_only_tipcorrected_results.mat\n');
