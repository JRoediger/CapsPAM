% supp_combined_distance_angle_postop_only.m
%
% Combined distance+angle model, settings.train=0/settings.test=0 --
% same-condition, POSTOP-ONLY: training excludes intraop entirely (train=0
% excludes cond==0), evaluated on postop (test=0 -> cond==1 tested). This is
% the postop-cohort analogue of supp_distance_intraop_only.m's
% train=1/test=1 (same-condition intraop-only) run, but for the combined
% distance+angle model instead of distance alone.
%
% Implementation note: since both train and test are restricted to postop
% (cond==1) here, this script pre-filters dataComb/ovComb to cond==1 ONCE
% and runs a single-cohort LOOCV loop -- deliberately NOT reusing
% supp_combined_distance_angle_full.m's pattern of looping testCond=[0,1]
% over the full pooled table and filtering by raw dataComb.cond, since that
% pattern is what caused a real postop/intraop label-swap bug there (see
% project memory "Combined model on the FULL pooled dataset via masked
% angle terms" -- CORRECTED section). With only one cohort present after
% filtering, there is nothing left to mislabel.
%
% Reuses the full-masked feature checkpoint (dist_1..10, hasAngle,
% cosA_eff, sinA_eff already built for ALL 8 postop contacts, both
% cohorts) -- just drops the intraop rows before fitting. All 8 postop
% contacts kept (not restricted to directional 2-7 only): ring contacts
% (hasAngle=0) still contribute their distance signal, with angle terms
% masked to exactly zero for them, matching the recommended full-masked
% approach.
%
% No `cond*` terms in the formula: cond is constant (=1, postop) throughout
% this population once intraop rows are dropped, so a cond interaction
% would be degenerate -- mirrors definemdlfm.m's own behaviour of dropping
% cond* terms whenever settings.train ~= 2. Random effects: (1|hemID) not
% (cond|hemID), for the same reason (no cond variation to put a random
% slope on).

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

S = load(fullfile(repoRoot, 'supp_combined_full_masked_features.mat'), 'dataComb', 'ovComb', 'distSegCols');
dataComb = S.dataComb; ovComb = S.ovComb; distSegCols = S.distSegCols;

% train=0 excludes cond==0 (intraop) from training; test=0 evaluates
% cond==1 (postop) -- with only postop (cond==1) present, both conditions
% are satisfied simultaneously by filtering to cond==1 once.
dataComb = dataComb(dataComb.cond == 1, :);
ovComb   = ovComb(ovComb.cond == 1, :);
fprintf('Postop-only (train=0/test=0): %d flat rows, %d trajectories.\n', height(dataComb), height(ovComb));

ncomp = 4;
settingsPCA.ncomp = ncomp;
fm = ['ClinAny ~ Amplitude + PCAdist_1+PCAdist_2+PCAdist_3+PCAdist_4' ...
      ' + Amplitude*cosA_eff + Amplitude*sinA_eff + (1|hemID)'];
fprintf('Formula: %s\n', fm);

pats = unique(dataComb.Code, 'stable');
dataComb.yhat = nan(height(dataComb), 1);
ovComb.yhat   = nan(height(ovComb), 1);

warning('off', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');
for i = 1:numel(pats)
    indtrain = dataComb.Code ~= pats(i);
    indtest  = dataComb.Code == pats(i);
    indtest_ov = ovComb.Code == pats(i);
    if ~any(indtest), continue; end

    distMatAll = table2array(dataComb(:, distSegCols));
    wPAMpca = applypcaonpam(distMatAll, settingsPCA, indtrain);
    for k = 1:ncomp
        dataComb.(sprintf('PCAdist_%d', k)) = wPAMpca(:, k);
    end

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

[~, ~, ~, auc] = perfcurve(dataComb.ClinAny, dataComb.yhat, 1);
cod = getCoD(ovComb.yhat, ovComb.ClinAny);
mae = nanmean(abs(ovComb.yhat - ovComb.ClinAny));

ovRank = ovComb; ovRank.Contact = categorical(ovRank.Contact);
resRank = topBottomAccuracy_new(ovRank, '1', 1);
dl = resRank(strcmp(resRank.contactMode,'dir_level') & strcmp(resRank.mode,'bottom'), :);

fprintf('\n=== Combined distance+angle, train=0/test=0 (same-condition, postop-only) ===\n');
fprintf('AUC=%.3f COD=%.1f%% MAE=%.2f mA n=%d\n', auc, cod*100, mae, height(ovComb));
fprintf('Ranking (dir_level, bottom): %.1f%% (chance %.1f%%, p=%.3g)\n', dl.acc_pct, dl.chance_pct, dl.pval);
fprintf('\n[for comparison -- distance-only, cond|hemID, train=2, postop: AUC 0.969/COD 27.0%%/MAE 0.66mA/ranking 84.1%%]\n');
fprintf('[for comparison -- combined, cond|hemID, train=2 pooled, postop (corrected): AUC 0.968/COD 26.4%%/MAE 0.65mA/ranking 84.1%%]\n');

save(fullfile(repoRoot, 'supp_combined_distance_angle_postop_only_results.mat'), 'auc', 'cod', 'mae', 'dl', 'ovComb');
fprintf('\nSaved supp_combined_distance_angle_postop_only_results.mat\n');
