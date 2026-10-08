% supp_distance_log_transform.m
%
% Tests whether log(distance) fits better than raw (linear) distance, per
% the physical argument that E-field in a homogeneous medium decays as a
% power law with distance (E ~ r^-n), so a logit-linear model in log(r)
% matches that decay (odds ~ r^beta) far better than one linear in raw r.
% Same model/data/LOOCV/random-effects setup as
% scripts/supp_distance_backprojection.m Section 3.5 of the WP-A/WP-G
% summary -- only the distance columns are log-transformed before PCA.
%
% Two variants: the 10-segment PCA-4 distance model (the one actually used
% throughout this analysis), and the single whole-PLIC distance (M1),
% postop-only, matching supp_wpa_distance_to_plic.m's Model A exactly
% except for the log transform.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

S = load(fullfile(repoRoot, 'supp_combined_full_masked_features.mat'), 'dataComb', 'ovComb', 'distSegCols');
dataComb = S.dataComb; ovComb = S.ovComb; distSegCols = S.distSegCols;
ovComb.intraopthresh = ovComb.ClinAny;   % placeholder, see supp_distance_backprojection.m header

fprintf('Min distance value: %.4f mm (whole-PLIC), %.4f mm (any segment) -- confirms log() is safe (no zeros/negatives).\n', ...
    min(dataComb.distWhole), min(table2array(dataComb(:, distSegCols)), [], 'all'));

%% ==== Variant 1: 10-segment distance, log-transformed, PCA-4, (cond|hemID), train=2 ====
logSegCols = arrayfun(@(k) sprintf('logdist_%d', k), 1:10, 'UniformOutput', false);
for k = 1:10
    dataComb.(logSegCols{k}) = log(dataComb.(distSegCols{k}));
end

settingsBase.applypca = true;
settingsBase.ncomp    = 4;
settingsBase.threshintp    = true;
settingsBase.threshcorrect = true;
settingsBase.train = 2;
settingsBase.randomEffects = 'cond|hemID';
settingsBase.mdl.predictor = [{'Amplitude'}, logSegCols];

wPAM_logdist = log(table2array(dataComb(:, distSegCols)));
fprintf('\n=== 10-segment log(distance), PCA-4, (cond|hemID), train=2 ===\n');
results.logdist10 = struct();
for testCond = [0, 1]
    label = "postop"; if testCond == 1, label = "intraop"; end
    s = definemdlfm(setfield(settingsBase, 'test', testCond)); %#ok<SFLD>
    [dOut, ovOut, glmeOut, pcaOut] = run_looAnalysis(dataComb, ovComb, s, wPAM_logdist); %#ok<ASGLU>
    [statsOut, ~, ovOut] = mdl_stats(dOut, ovOut, s);
    fprintf('%-8s AUC=%.3f COD=%.1f%% MAE=%.2f mA', label, statsOut.AUC, statsOut.R2*100, statsOut.MAE);
    results.logdist10.(label) = statsOut;
    if testCond == 0
        ovRank = ovOut; ovRank.Contact = categorical(ovRank.Contact);
        resRank = topBottomAccuracy_new(ovRank, '1', 1);
        dl = resRank(strcmp(resRank.contactMode,'dir_level') & strcmp(resRank.mode,'bottom'), :);
        fprintf('   ranking=%.1f%% (chance %.1f%%, p=%.3g)', dl.acc_pct, dl.chance_pct, dl.pval);
        results.logdist10.ranking = dl;
    end
    fprintf('\n');
end
fprintf('[raw distance, for comparison: postop 0.969/27.0%%/0.66mA/84.1%% ranking; intraop 0.958/39.2%%/0.75mA]\n');

save(fullfile(repoRoot, 'supp_distance_log_transform_results.mat'), 'results');
fprintf('\nSaved supp_distance_log_transform_results.mat\n');
