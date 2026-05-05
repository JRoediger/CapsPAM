function [stats, elestats, overview] = mdl_stats(data, overview, settings)
% mdl_stats  Compute prediction performance metrics for a LOOCV run.
%
%   Three levels of evaluation are performed:
%
%   1. Binary classification (data table, row level)
%      AUC: area under the ROC curve for ClinAny (0/1) vs. yhat (probability).
%      Measures how well the model distinguishes SE-present from SE-absent
%      amplitude steps across all trajectories and patients.
%
%   2. Threshold prediction (overview table, trajectory level)
%      COD (R²): coefficient of determination between predicted and actual
%      thresholds.  Computed by getCoD (1 - SS_res/SS_tot), can be negative.
%      MAE / RMSE: mean absolute / root-mean-square error in mA.
%      Baseline comparisons: amplitude mean (amppred) and intraop regression
%      (introppred) are evaluated by the same metrics for reference.
%
%   3. Directional accuracy (postop only, contacts 2–7)
%      Contacts 1 and 8 are ring contacts; contacts 2–7 form two sets of three
%      directional contacts (2–4 distal ring, 5–7 proximal ring).  Within each
%      set of 3, we ask: does the model correctly rank which contact has the
%      lowest (safest) or highest threshold?
%      accdirminThresh: fraction of triplets where the lowest-threshold contact
%                       is correctly identified.
%      accdirmaxThresh: fraction of triplets where the highest-threshold contact
%                       is correctly identified.
%      p-values from one-tailed binomial test against random chance (1/3).
%
%   Inputs
%     data      - flat table with ClinAny (binary) and yhat (probability) columns
%     overview  - per-trajectory table with ClinAny (threshold, mA), yhat,
%                 yhatRaw, yhatlCI/yhatuCI, amppred, introppred, cond, hemID,
%                 Contact, intraopthresh
%     settings  - must contain .test (0=postop, 1=intraop)
%
%   Outputs
%     stats     - struct with AUC, R2, MAE, RMSE, directional accuracy, …
%     elestats  - per-electrode breakdown table (one row per hemID)
%     overview  - augmented with resids, residsRaw, sigma, residsStand

%% Binary classification (data level)
[~, ~, ~, stats.AUC] = perfcurve(data.ClinAny, data.yhat, 1);
t = 0.5;
stats.acc = mean((data.yhat(~isnan(data.yhat)) > t) == data.ClinAny(~isnan(data.yhat)));

%% Threshold prediction (overview level)
% resids: signed error in mA (positive = model over-predicts threshold)
% sigma:  estimated standard deviation from the 95% CI half-width
overview.resids      = overview.ClinAny - overview.yhat;
overview.residsRaw   = overview.ClinAny - overview.yhatRaw;
overview.sigma       = (overview.yhatuCI - overview.yhatlCI) / (2 * 1.96);
overview.residsStand = (overview.ClinAny - overview.yhat) ./ overview.sigma;

stats.ME   = nanmean(overview.resids);
stats.SD   = nanstd(overview.resids);
stats.MAE  = nanmean(abs(overview.resids));
stats.MAE_raw  = nanmean(abs(overview.residsRaw));
stats.RMSE = sqrt(nanmean(overview.resids .^ 2));
stats.n    = sum(~isnan(overview.resids));

[stats.PearR, stats.PearRp] = corr(overview.yhat, overview.ClinAny, ...
    'Rows', 'complete', 'Type', 'Pearson');

% COD (coefficient of determination, R²): getCoD = 1 - SS_res/SS_tot.
% Unlike R from corr, COD penalises both slope deviations and offset bias.
stats.R2 = getCoD(overview.yhat, overview.ClinAny);

% Baseline 1: amplitude mean — constant predictor equal to training mean threshold.
ampresids = overview.amppred - overview.ClinAny;
stats.MAE_Amplitude   = nanmean(abs(ampresids));
stats.pMAE_Amplitude  = signrank(abs(ampresids), abs(overview.resids));

% Baseline 2: intraop → postop linear regression.
stats.R2_intraop  = getCoD(overview.introppred, overview.ClinAny);
stats.MAE_intraop = nanmean(abs(overview.introppred - overview.ClinAny));

%% Directional accuracy (postop only — contacts 2–7 form a 3×2 directional grid)
% Contacts 2–4 and 5–7 are directional contacts arranged 120° apart on each
% of two rings.  Within each triplet (3 contacts on the same ring), ranking
% by threshold tests whether the model can identify the safest direction.
% This metric is only meaningful for postop data where directional contacts exist.
if settings.test == 0
    tbltmp = overview(overview.cond ~= settings.test & ...
                      overview.Contact ~= "1" & overview.Contact ~= "8", :);
    dir_y       = reshape(tbltmp.ClinAny, 3, []);
    dir_yhat    = reshape(tbltmp.yhat, 3, []);

    % Circular diff captures the relative ordering within each triplet.
    dir_ydiff   = diff([dir_y;    dir_y(1, :)]);
    dir_yhatdiff = diff([dir_yhat; dir_yhat(1, :)]);
    [stats.DirSpearR, ~] = corr(dir_ydiff(:), dir_yhatdiff(:), ...
        'Rows', 'complete', 'Type', 'Spearman');

    % Sort contacts within each triplet by threshold rank (1=lowest, 3=highest).
    [~, maxind_y]    = sort(dir_y,    1);
    [~, maxind_yhat] = sort(dir_yhat, 1);
    removenan = isnan(sum([dir_y; dir_yhat]));
    dircorrect = (maxind_y == maxind_yhat);
    dircorrect(:, removenan) = [];
    n = size(dircorrect, 2);
    stats.accdirminThresh   = mean(dircorrect(1, :));
    stats.accdirminThresh_p = 1 - binocdf(sum(dircorrect(1, :)) - 1, n, 1/3);
    stats.accdirmaxThresh   = mean(dircorrect(3, :));
    stats.accdirmaxThresh_p = 1 - binocdf(sum(dircorrect(3, :)) - 1, n, 1/3);
else
    stats.accdirminThresh   = nan;
    stats.accdirminThresh_p = nan;
    stats.accdirmaxThresh   = nan;
    stats.accdirmaxThresh_p = nan;
    stats.DirSpearR         = nan;
end

%% Per-electrode breakdown
% One row per hemID (patient×hemisphere).  Computes the same metrics as the
% global stats block but restricted to each electrode's contacts.
allhemIDs = unique(overview.hemID, 'stable');
elestats = table();
for i = 1:length(allhemIDs)
    hemIDind = overview.hemID == allhemIDs(i) & overview.cond ~= settings.test;
    if sum(hemIDind) == 0
        continue
    end
    tbltmp = overview(hemIDind, :);
    elestats.hemID(i)    = allhemIDs(i);
    elestats.ntot(i)     = sum(hemIDind);
    elestats.nclin(i)    = sum(~isnan(tbltmp.ClinAny));
    elestats.nclinhat(i) = sum(~isnan(tbltmp.yhat));
    elestats.neval(i)    = sum(~isnan(tbltmp.yhat + tbltmp.ClinAny));
    elestats.ME(i)       = nanmean(tbltmp.resids);
    elestats.SD(i)       = nanstd(tbltmp.resids);
    elestats.MAE(i)      = nanmean(abs(tbltmp.resids));
    elestats.RMSE(i)     = sqrt(nanmean(tbltmp.resids .^ 2));
    try
        [elestats.PearR(i), elestats.Pearp(i)] = corr(tbltmp.yhat, tbltmp.ClinAny, ...
            'Rows', 'complete', 'Type', 'Pearson');
        [elestats.SpeaR(i), elestats.Spearp(i)] = corr(tbltmp.yhat, tbltmp.ClinAny, ...
            'Rows', 'complete', 'Type', 'Spearman');
    catch
        elestats.Pearp(i)  = nan;  elestats.PearR(i)  = nan;
        elestats.Spearp(i) = nan;  elestats.SpeaR(i)  = nan;
    end
    elestats.R2(i) = getCoD(tbltmp.yhat, tbltmp.ClinAny);

    if settings.test == 0
        dir_y    = reshape(tbltmp.ClinAny(tbltmp.Contact ~= "1" & tbltmp.Contact ~= "8"), 3, 2);
        dir_yhat = reshape(tbltmp.yhat(tbltmp.Contact ~= "1" & tbltmp.Contact ~= "8"),    3, 2);
        dir_ydiff    = diff([dir_y;    dir_y(1, :)]);
        dir_yhatdiff = diff([dir_yhat; dir_yhat(1, :)]);
        try
            [elestats.DirSpearR(i), elestats.DirSpearp(i)] = corr(dir_ydiff(:), dir_yhatdiff(:), ...
                'Rows', 'complete', 'Type', 'Spearman');
            [elestats.DirPearR(i),  elestats.DirPearp(i)]  = corr(dir_ydiff(:), dir_yhatdiff(:), ...
                'Rows', 'complete', 'Type', 'Pearson');
        catch
            elestats.DirSpearp(i) = nan;  elestats.DirSpearR(i) = nan;
            elestats.DirPearp(i)  = nan;  elestats.DirPearR(i)  = nan;
        end
        [~, rank]     = sort(dir_y,    1);
        [~, rank_hat] = sort(dir_yhat, 1);
        elestats.BottomDirPerc(i) = mean(rank(1, :) == rank_hat(1, :)) * 100;
        elestats.TopDirPerc(i)    = mean(rank(3, :) == rank_hat(3, :)) * 100;
        elestats.AllDirPerc(i)    = sum(rank == rank_hat, 'all') * 100 / 6;
    end
end
elestats(elestats.nclinhat == 0, :) = [];
stats.meanPearRele = nanmean(elestats.PearR);

%% Min/max/mean threshold per electrode — PAM model vs. intraop baseline
% For the postop test set, computes R² of predicted vs. actual thresholds
% separately for the minimum, maximum, and mean threshold per electrode.
% This tests whether the model captures within-electrode threshold range
% (spread across directional contacts) in addition to the mean.
if settings.test ~= 1
    tmp       = overview(overview.cond == 1, :);
    allhemIDs = unique(tmp.hemID);
    nhem      = length(allhemIDs);
    minmaxmean_clin       = nan(nhem, 3);
    minmaxmean_yhat       = nan(nhem, 3);
    minmaxmean_intraoppred = nan(nhem, 1);

    for i = 1:nhem
        ind = tmp.hemID == allhemIDs(i);
        minmaxmean_clin(i, 1) = min(tmp.ClinAny(ind));
        minmaxmean_clin(i, 2) = max(tmp.ClinAny(ind));
        minmaxmean_clin(i, 3) = nanmean(tmp.ClinAny(ind));
        minmaxmean_yhat(i, 1) = min(tmp.yhat(ind));
        minmaxmean_yhat(i, 2) = max(tmp.yhat(ind));
        minmaxmean_yhat(i, 3) = mean(tmp.yhat(ind));
        minmaxmean_intraoppred(i) = mean(tmp.introppred(ind));
    end

    lm1 = fitlm(minmaxmean_clin(:, 1), minmaxmean_yhat(:, 1));
    lm2 = fitlm(minmaxmean_clin(:, 2), minmaxmean_yhat(:, 2));
    lm3 = fitlm(minmaxmean_clin(:, 3), minmaxmean_yhat(:, 3));
    lm4 = fitlm(minmaxmean_clin(:, 1), minmaxmean_intraoppred);
    lm5 = fitlm(minmaxmean_clin(:, 2), minmaxmean_intraoppred);
    lm6 = fitlm(minmaxmean_clin(:, 3), minmaxmean_intraoppred);

    stats.R2_minmaxmean_perEle_yHat    = [lm1.Rsquared.Ordinary, lm2.Rsquared.Ordinary, lm3.Rsquared.Ordinary];
    stats.R2_minmaxmean_perEle_intraop = [lm4.Rsquared.Ordinary, lm5.Rsquared.Ordinary, lm6.Rsquared.Ordinary];
else
    stats.R2_minmaxmean_perEle_yHat    = nan;
    stats.R2_minmaxmean_perEle_intraop = nan;
end
end
