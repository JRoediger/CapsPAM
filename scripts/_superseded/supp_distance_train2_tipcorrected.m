% supp_distance_train2_tipcorrected.m
%
% Distance-only model, (cond|hemID), train=2, ALL 8 postop contacts,
% evaluated separately on postop (test=0) and intraop (test=1) -- same
% configuration as supp_all_models_randomeffects.m section 2, but using the
% tip-corrected intraop contact centroid (0.5mm proximal from the physical
% tip along the Tip-Tail axis, onto the 1mm contact's center) -- see
% supp_distance_tip_correction_features.m for the correction itself.
% Postop is unaffected by the correction (Lead-DBS contact centers, not
% tip markers), so any change here is driven entirely by the intraop side
% of the pooled training data and by the intraop-tested metrics.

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
settingsBase.train = 2;
settingsBase.randomEffects = 'cond|hemID';
settingsBase.mdl.predictor = [{'Amplitude'}, arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false)];

results = struct();
for testCond = [0, 1]
    label = "postop"; if testCond == 1, label = "intraop"; end
    s = definemdlfm(setfield(settingsBase, 'test', testCond)); %#ok<SFLD>
    fprintf('Formula (%s): %s\n', label, s.fm);
    wPAM_dist = table2array(dataComb(:, distSegCols));
    [dOut, ovOut, glmeOut, pcaOut] = run_looAnalysis(dataComb, ovComb, s, wPAM_dist); %#ok<ASGLU>
    [stats, ~, ovOut] = mdl_stats(dOut, ovOut, s);
    fprintf('Distance (TIP-CORRECTED) %-8s AUC=%.3f COD=%.1f%% MAE=%.2f mA n=%d\n', ...
        label, stats.AUC, stats.R2*100, stats.MAE, stats.n);
    results.(label).stats = stats;
    results.(label).ovOut = ovOut;
end

fprintf('\n[for comparison -- uncorrected (tip), train=2: postop AUC 0.969/COD 27.0%%/MAE 0.66mA; intraop AUC 0.958/COD 39.2%%/MAE 0.75mA]\n');

save(fullfile(repoRoot, 'supp_distance_train2_tipcorrected_results.mat'), 'results');
fprintf('\nSaved supp_distance_train2_tipcorrected_results.mat\n');
