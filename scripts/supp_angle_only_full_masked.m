% supp_angle_only_full_masked.m
%
% Angle-only model on the SAME full pooled basis as
% supp_combined_distance_angle_full.m -- both cohorts, all 8 postop
% contacts, angle terms masked to zero where undefined (ring contacts,
% intraop), (cond|hemID) random effects. Completes the PAM / distance /
% angle / combined comparison on a single consistent footing.
%
% Reuses the feature checkpoint from supp_combined_distance_angle_full.m
% (dataComb/ovComb already have hasAngle/cosA_eff/sinA_eff/cond/hemID) --
% no need to recompute the distance or angle joins.
%
% Formula: ClinAny ~ cond*Amplitude + Amplitude*cosA_eff + Amplitude*sinA_eff
%                     + (cond|hemID)
% (no cond* on the angle terms -- see supp_combined_distance_angle_full.m's
% header for why: cosA_eff/sinA_eff are already identically zero for every
% cond=0 row by construction, so cond:cosA_eff would be collinear with the
% cosA_eff main effect.)

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

S = load(fullfile(repoRoot, 'supp_combined_full_masked_features.mat'), 'dataComb', 'ovComb');
dataComb = S.dataComb;
ovComb = S.ovComb;
fprintf('Loaded checkpoint: %d flat rows, %d trajectories, %d (%.1f%%) with angle available.\n', ...
    height(dataComb), height(ovComb), sum(dataComb.hasAngle), 100*mean(dataComb.hasAngle));

fm = 'ClinAny ~ cond*Amplitude + Amplitude*cosA_eff + Amplitude*sinA_eff + (cond|hemID)';

pats = unique(dataComb.Code, 'stable');
dataComb.yhat = nan(height(dataComb), 1);
ovComb.yhat   = nan(height(ovComb), 1);

warning('off', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');
for i = 1:numel(pats)
    indtrain = dataComb.Code ~= pats(i);
    indtest  = dataComb.Code == pats(i);
    indtest_ov = ovComb.Code == pats(i);
    if ~any(indtest), continue; end

    train = dataComb(indtrain, :);
    test  = dataComb(indtest, :);

    glme = fitglme(train, fm, 'link', 'logit', 'distribution', 'Binomial', 'FitMethod', 'Laplace');
    yhat_row = predict(glme, test, 'Conditional', false);
    dataComb.yhat(indtest) = yhat_row;
    test.yhat = yhat_row;

    threshAmp_hat_raw = getinterpresults(100, glme, test, 0.5);
    train.yhat = predict(glme, train, 'Conditional', false);
    threshAmp_hat_raw_train = getinterpresults(100, glme, train, 0.5);
    threshAmp_train = train.ClinDouble(1:14:end);
    validCal = ~isnan(threshAmp_hat_raw_train) & ~isnan(threshAmp_train);
    lmcal = fitlm(threshAmp_hat_raw_train(validCal), threshAmp_train(validCal));
    ovComb.yhat(indtest_ov) = predict(lmcal, threshAmp_hat_raw);
end
warning('on', 'all');

fprintf('\n%-10s %8s %8s %8s %10s\n', 'Cohort', 'AUC', 'COD', 'MAE', 'dir_level bottom');
resultsAngleFull = struct();
for testCond = [0, 1]
    label = "postop"; if testCond == 1, label = "intraop"; end
    dSub = dataComb(dataComb.cond == testCond, :);
    ovSub = ovComb(ovComb.cond == testCond, :);
    [~, ~, ~, auc] = perfcurve(dSub.ClinAny, dSub.yhat, 1);
    cod = getCoD(ovSub.yhat, ovSub.ClinAny);
    mae = nanmean(abs(ovSub.yhat - ovSub.ClinAny));
    fprintf('%-10s %8.3f %7.1f%% %6.2f mA', label, auc, cod*100, mae);
    resultsAngleFull.(label).stats = struct('AUC', auc, 'COD', cod, 'MAE', mae);
    if testCond == 0
        ovRank = ovComb; ovRank.Contact = categorical(ovRank.Contact);
        resRank = topBottomAccuracy_new(ovRank, '1', 1);
        dl = resRank(strcmp(resRank.contactMode,'dir_level') & strcmp(resRank.mode,'bottom'), :);
        fprintf('   %.1f%% (p=%.3g)', dl.acc_pct, dl.pval);
        resultsAngleFull.postop.ranking = dl;
    end
    fprintf('\n');
end

save(fullfile(repoRoot, 'supp_angle_only_full_masked_results.mat'), 'dataComb', 'ovComb', 'resultsAngleFull');
fprintf('\nSaved supp_angle_only_full_masked_results.mat\n');
