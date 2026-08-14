function [data, overview, glme, pcainfo] = run_looAnalysis(data, overview, settings, wPAMorig)
% run_looAnalysis  Leave-one-patient-out cross-validation of the GLME model.
%
%   For each patient the model is trained on all other patients' data and
%   evaluated on the held-out patient's target condition.  After the loop, a
%   final model is fitted on all data (for back-projection coefficient
%   extraction).
%
%   ── LOOCV strategy ───────────────────────────────────────────────────
%   "Leave-one-patient-out" (not leave-one-observation-out) is used because
%   multiple contacts and amplitude steps from the same patient are correlated.
%   Leaving out all rows of a patient guarantees that the test set is truly
%   independent of training.
%
%   ── Test and train index logic ───────────────────────────────────────
%   settings.test  : condition value whose rows are the TEST set (0 or 1).
%   settings.train : condition value excluded from TRAINING (2 = keep all).
%
%   For patient i:
%     indtest  = rows where Code==i  AND cond != settings.test
%                → selects the held-out patient, correct condition
%                  (e.g. test=0 → keep cond==1==postop rows as test)
%     indtrain = rows where Code!=i  AND cond != settings.train
%                → all other patients, both conditions if train=2
%
%   The double-negation is intentional: cond ~= settings.test picks the
%   condition we WANT to test (postop when test=0), not the one we exclude.
%
%   ── PCA inside the loop (leakage prevention) ─────────────────────────
%   PCA is refitted inside each fold using only the training rows.  If PCA
%   were fitted on the full dataset (including test rows), the test patient's
%   PAM values would influence the principal axes, leaking information into
%   training.  Mean-centering uses only the training mean (pcainfo.mu).
%   All rows (including test) are then projected onto the training-derived axes.
%
%   ── Baseline predictors ──────────────────────────────────────────────
%   Two baselines are stored for comparison in mdl_stats:
%   - amppred:    mean training-set threshold (constant predictor, "knows only
%                 the population average")
%   - introppred: linear regression intraopthresh → postop threshold using
%                 the training set ("best simple clinical baseline")
%
%   ── Threshold calibration ────────────────────────────────────────────
%   The GLME logit output is monotone in amplitude but may have a systematic
%   offset.  With threshcorrect=true, a linear calibration model is fitted on
%   training-set predictions vs. ground truth and applied to the test
%   predictions.  This corrects for offset/scale bias without changing the
%   ranking (AUC).
%
%   Inputs
%     data      - flat table (14 amplitude rows per trajectory) with
%                 ClinAny, cond, Amplitude, hemID, Code, …
%     overview  - one row per trajectory with ClinDouble thresholds
%     settings  - model configuration struct (see definemdlfm, run_all)
%                   .test  : condition held out as test  (0=postop, 1=intraop)
%                   .train : condition excluded from train (2=use all)
%                   .threshintp, .threshcorrect, .ncomp, .fm
%     wPAMorig  - diameter-weighted PAM matrix (n_rows × n_CSTsegments)
%
%   Outputs
%     data      - augmented with yhat, yhatlCI, yhatuCI
%     overview  - augmented with yhat, yhatRaw, CIs, amppred, introppred
%     glme      - final GLME fitted on all data (used for back-projection)
%     pcainfo   - struct from the final PCA fit: coeff, mu, explained, scores

% Preallocate output columns with NaN so unfilled entries are identifiable.
data.yhat(:)          = nan;
data.yhatlCI(:)       = nan;
data.yhatuCI(:)       = nan;
overview.yhat(:)      = nan;
overview.yhatRaw(:)   = nan;
overview.yhatlCI(:)   = nan;
overview.yhatuCI(:)   = nan;
overview.amppred(:)   = nan;
overview.introppred(:) = nan;

allpats = unique(data.Code, 'stable');
npats   = length(allpats);

% Suppress benign GLME convergence warnings that occur in some folds
% (final parameter solution meets tolerances despite the warning).
warning('off', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');
warning('off', 'stats:LinearModel:RankDefDesignMat');

for i = 1:npats
    % Test rows: held-out patient, target condition only.
    % E.g. test=0 → indtest picks rows where cond==1 (postop) for patient i.
    indtest_overview  = allpats(i) == overview.Code & overview.cond ~= settings.test;
    indtest_data      = allpats(i) == data.Code     & data.cond     ~= settings.test;

    % Training rows: all other patients, all conditions (train=2 keeps both).
    indtrain_overview = allpats(i) ~= overview.Code & overview.cond ~= settings.train;
    indtrain_data     = allpats(i) ~= data.Code     & data.cond     ~= settings.train;

    % Refit PCA on training rows only, then project all rows into PC space.
    % Columns PCAtract_1…ncomp are written into data and overview for this fold.
    [wPAM, pcainfo] = applypcaonpam(wPAMorig, settings, indtrain_data);
    for ni = 1:settings.ncomp
        data.(['PCAtract_', num2str(ni)])     = wPAM(:, ni);
        overview.(['PCAtract_', num2str(ni)]) = mean(reshape(wPAM(:, ni), 14, []))';
    end

    test  = data(indtest_data, :);
    train = data(indtrain_data, :);
    if ~height(test)
        continue   % patient has no test rows in this condition — skip
    end

    % Fit GLME on training data. With settings.randomEffects left at the
    % default 'none' this is exactly the paper's fixed-effects-only model.
    % FitMethod='Laplace' is required whenever a random-effects term is
    % present, for a valid (comparable) likelihood — the default fit
    % method gives non-comparable log-likelihoods across different
    % random-effects structures. See definemdlfm.m for the available
    % settings.randomEffects options.
    if settings.hasRandomEffects
        glme = fitglme(train, settings.fm, 'link', 'logit', 'distribution', 'Binomial', ...
            'FitMethod', 'Laplace');
    else
        glme = fitglme(train, settings.fm, 'link', 'logit', 'distribution', 'Binomial');
    end

    % Row-level probability predictions and 95% confidence intervals.
    % 'Conditional', false is required when random effects are present:
    % the held-out patient's hemID/Code groups are, by construction of
    % leave-one-patient-out CV, never in the training data, so a
    % conditional (BLUP-based) prediction would error on the unseen
    % group. Marginal prediction is also the statistically correct choice
    % for a genuinely new patient, whose electrode-specific deviation is
    % unknowable in advance.
    if settings.hasRandomEffects
        [pred_data, ci_data] = predict(glme, test, 'Conditional', false);
    else
        [pred_data, ci_data] = predict(glme, test);
    end
    test.yhat = pred_data;

    % Trajectory-level threshold predictions (with optional calibration).
    % predict_thresholds converts the probability curve to a threshold [mA]
    % and optionally applies a linear calibration using training-set ground truth.
    [pred_overview, ci_overview, pred_overview_raw] = ...
        predict_thresholds(glme, train, test, 0.5, settings.threshintp, settings.threshcorrect);

    data.yhat(indtest_data)    = pred_data;
    data.yhatlCI(indtest_data) = ci_data(:, 1);
    data.yhatuCI(indtest_data) = ci_data(:, 2);

    overview.yhat(indtest_overview)    = pred_overview;
    overview.yhatRaw(indtest_overview) = pred_overview_raw;
    overview.yhatlCI(indtest_overview) = ci_overview(:, 1);
    overview.yhatuCI(indtest_overview) = ci_overview(:, 2);

    % Baseline 1: population mean (training-set average threshold).
    overview.amppred(indtest_overview) = nanmean(overview.ClinAny(indtrain_overview));

    % Baseline 2: linear regression from intraop threshold.
    % ClinAny in overview = ClinDouble (continuous threshold) — see loadpamdata.
    lmintraop = fitlm(overview(indtrain_overview, :), 'ClinAny ~ intraopthresh');
    overview.introppred(indtest_overview) = predict(lmintraop, overview(indtest_overview, :));
end

% ── Final model on the full training set ─────────────────────────────────
% After the LOOCV loop the last pcainfo/glme belong to the last fold only.
% We refit PCA and GLME on all available data to obtain stable coefficients
% for back-projection (backproject_glme_cond uses glme.Coefficients).
% The PCAtract columns in data and overview are also updated to reflect
% the full-data PCA axes (used when saving trained_model.mat).
[wPAM, pcainfo] = applypcaonpam(wPAMorig, settings);
for ni = 1:settings.ncomp
    data.(['PCAtract_', num2str(ni)])     = wPAM(:, ni);
    overview.(['PCAtract_', num2str(ni)]) = mean(reshape(wPAM(:, ni), 14, []))';
end
train = data(data.cond ~= settings.train, :);
if settings.hasRandomEffects
    glme = fitglme(train, settings.fm, 'link', 'logit', 'distribution', 'Binomial', ...
        'FitMethod', 'Laplace');
else
    glme = fitglme(train, settings.fm, 'link', 'logit', 'distribution', 'Binomial');
end

warning('on', 'all');
end


%% ── Local helpers ─────────────────────────────────────────────────────────

function [threshAmp_hat_test, threshAmp_hatCI_test, threshAmp_hat_raw] = ...
        predict_thresholds(glme, train, test, t, intp, threshcorrect)
% Convert per-row probability predictions to a single threshold [mA] per
% trajectory, with optional linear calibration against training ground truth.
%
%   t            - probability threshold (0.5 = 50% SE probability)
%   intp         - true → sub-bin interpolation via getinterpresults (100 steps)
%   threshcorrect - true → fit linear calibration on training predictions
%
%   Calibration: the raw GLME threshold estimate may be systematically offset
%   from the true threshold.  We fit lm: ClinDouble ~ f(predicted_threshold)
%   on the training set and apply it to test predictions.  This removes bias
%   while preserving rank order (AUC unchanged).

ninterp = 100;

if intp
    % Sub-bin interpolation: linearly interpolate predictors between the two
    % amplitude steps flanking the 50% crossing, recompute logit at 100
    % intermediate points, and find the crossing with greater precision.
    threshAmp_hat_raw = getinterpresults(ninterp, glme, test, t);
else
    ampsraw_test      = identthreshold(test.yhat, test.Amplitude, t);
    threshAmp_hat_raw = mean(ampsraw_test, 2);
end

if threshcorrect
    % Predict on training set to build the calibration model.
    % Conditional=0 → population-level prediction (marginalises random effects),
    % consistent with how test predictions are made for unseen patients.
    train.yhat = predict(glme, train, 'Conditional', 0);
    if intp
        threshAmp_hat_raw_train = getinterpresults(ninterp, glme, train, t);
    else
        ampsraw_train           = identthreshold(train.yhat, train.Amplitude, t);
        threshAmp_hat_raw_train = mean(ampsraw_train, 2);
    end
    % ClinDouble is replicated across all 14 rows; take first row per trajectory.
    threshAmp_train = train.ClinDouble(1:14:end);
    lmcal = fitlm(threshAmp_hat_raw_train, threshAmp_train);
    [threshAmp_hat_test, threshAmp_hatCI_test] = ...
        predict(lmcal, threshAmp_hat_raw, 'Prediction', 'observation');
else
    threshAmp_hat_test   = threshAmp_hat_raw;
    threshAmp_hatCI_test = nan(length(threshAmp_hat_test), 2);
end
end
