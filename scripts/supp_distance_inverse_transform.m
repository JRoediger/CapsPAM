% supp_distance_inverse_transform.m
%
% Follow-up to supp_distance_log_transform.m: log(r) is monotonic and
% unbounded, not peaked/decaying -- it doesn't actually look like an
% E-field curve. Tests transforms that DO: 1/r (line-source
% approximation) and 1/r^2 (point-source approximation), both raw and
% with a +1mm stabilizing offset (1/(r+1), 1/(r+1)^2) to temper the
% leverage a handful of very-close contacts (min observed distance
% 0.045mm) would otherwise get -- exactly the mechanism that hurt the
% log-transform fit (see supp_distance_log_transform.m / project memory).
%
% Same model/data/LOOCV/(cond|hemID)/train=2 setup as
% supp_distance_backprojection.m and supp_distance_log_transform.m --
% only the distance-column transform changes.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

S = load(fullfile(repoRoot, 'supp_combined_full_masked_features.mat'), 'dataComb', 'ovComb', 'distSegCols');
dataComb0 = S.dataComb; ovComb = S.ovComb; distSegCols = S.distSegCols;
ovComb.intraopthresh = ovComb.ClinAny;

rawSeg = table2array(dataComb0(:, distSegCols));
fprintf('Raw distance range: [%.3f, %.3f] mm\n', min(rawSeg,[],'all'), max(rawSeg,[],'all'));
fprintf('1/r range:   [%.2f, %.2f]\n', 1./max(rawSeg,[],'all'), 1./min(rawSeg,[],'all'));
fprintf('1/r^2 range: [%.2f, %.2f]\n', 1./max(rawSeg,[],'all')^2, 1./min(rawSeg,[],'all')^2);
fprintf('1/(r+1) range:   [%.3f, %.3f]\n', 1./(max(rawSeg,[],'all')+1), 1./(min(rawSeg,[],'all')+1));
fprintf('1/(r+1)^2 range: [%.3f, %.3f]\n\n', 1./(max(rawSeg,[],'all')+1)^2, 1./(min(rawSeg,[],'all')+1)^2);

transforms = struct( ...
    'name',    {'inv_r',        'inv_r2',        'inv_r1off',     'inv_r1off2'}, ...
    'label',   {'1/r',          '1/r^2',         '1/(r+1)',       '1/(r+1)^2'}, ...
    'fn',      {@(r) 1./r,      @(r) 1./r.^2,    @(r) 1./(r+1),   @(r) 1./(r+1).^2});

settingsBase.applypca = true;
settingsBase.ncomp    = 4;
settingsBase.threshintp    = true;
settingsBase.threshcorrect = true;
settingsBase.train = 2;
settingsBase.randomEffects = 'cond|hemID';

allResults = struct();
for t = 1:numel(transforms)
    tr = transforms(t);
    dataComb = dataComb0;
    tcols = arrayfun(@(k) sprintf('%s_%d', tr.name, k), 1:10, 'UniformOutput', false);
    for k = 1:10
        dataComb.(tcols{k}) = tr.fn(dataComb.(distSegCols{k}));
    end
    settingsBase.mdl.predictor = [{'Amplitude'}, tcols];
    wPAM_tr = tr.fn(rawSeg);

    fprintf('=== %s, PCA-4, (cond|hemID), train=2 ===\n', tr.label);
    res = struct();
    for testCond = [0, 1]
        label = "postop"; if testCond == 1, label = "intraop"; end
        s = definemdlfm(setfield(settingsBase, 'test', testCond)); %#ok<SFLD>
        [dOut, ovOut, glmeOut, pcaOut] = run_looAnalysis(dataComb, ovComb, s, wPAM_tr); %#ok<ASGLU>
        [statsOut, ~, ovOut] = mdl_stats(dOut, ovOut, s);
        fprintf('%-8s AUC=%.3f COD=%.1f%% MAE=%.2f mA', label, statsOut.AUC, statsOut.R2*100, statsOut.MAE);
        res.(label) = statsOut;
        if testCond == 0
            ovRank = ovOut; ovRank.Contact = categorical(ovRank.Contact);
            resRank = topBottomAccuracy_new(ovRank, '1', 1);
            dl = resRank(strcmp(resRank.contactMode,'dir_level') & strcmp(resRank.mode,'bottom'), :);
            fprintf('   ranking=%.1f%% (p=%.3g)', dl.acc_pct, dl.pval);
            res.ranking = dl;
        end
        fprintf('\n');
    end
    fprintf('\n');
    allResults.(tr.name) = res;
end

fprintf('[for comparison -- raw distance: postop 0.969/27.0%%/0.66mA/84.1%%; intraop 0.958/39.2%%/0.75mA]\n');
fprintf('[for comparison -- log distance: postop 0.962/19.1%%/0.67mA/77.3%%; intraop 0.953/36.7%%/0.77mA]\n');

save(fullfile(repoRoot, 'supp_distance_inverse_transform_results.mat'), 'allResults');
fprintf('\nSaved supp_distance_inverse_transform_results.mat\n');
