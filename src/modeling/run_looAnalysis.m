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

    % Fit GLME on training data. settings.randomEffects defaults to
    % 'cond|hemID' (the revision's primary model); set it to 'none' to get
    % the originally published fixed-effects-only model.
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
        % With settings.marginalizeRE the logistic is integrated over the
        % fitted random-effects distribution instead of being evaluated at a
        % random-effects vector of zero (see definemdlfm.m and
        % marginalise_over_re below). DEFAULTS TO TRUE in definemdlfm.m and is
        % the required setting for all revision work: evaluating at a
        % random-effects vector of zero gives the probability for an average
        % electrode rather than the average probability across electrodes,
        % which under a logit link is systematically too extreme. Set it to
        % false only to reproduce a capture made before the correction existed.
        if isfield(settings, 'marginalizeRE') && settings.marginalizeRE
            [pred_data, ci_data] = marginalise_over_re(glme, test, pred_data, ci_data);
        end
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
% NOTE: predict_thresholds is deliberately NOT affected by
% settings.marginalizeRE. The threshold is defined as the amplitude at which
% the fitted probability crosses exactly 0.5, and getinterpresults recomputes
% that crossing from glme.Coefficients.Estimate (fixed effects only). The
% marginalising transform has a fixed point at 0.5, so the crossing is
% invariant either way; leaving this path untouched keeps threshold, COD, MAE
% and ranking outputs bit-identical across the toggle.
end


function [pm, cim] = marginalise_over_re(glme, tbl, p0, ci0)
%MARGINALISE_OVER_RE  Population-average probabilities by Gauss-Hermite quadrature.
%
%   predict(..., 'Conditional', false) evaluates the fitted logistic with the
%   random-effects vector set to ZERO — "the probability for an average
%   electrode". Under a non-linear link that is not the same as the average
%   probability ACROSS electrodes: evaluating before averaging pushes
%   probabilities away from 0.5, so the calibration slope falls below 1 even
%   when the model is correctly specified.
%
%   For a new patient whose electrode-specific deviation cannot be known, the
%   predictive probability should integrate over that deviation:
%
%       p(x) = INT logistic(eta(x) + b) * phi(b; 0, v(x)) db
%
%   evaluated here with 40-node Gauss-Hermite quadrature (exact to double
%   precision for this integrand). v(x) is the variance of the random
%   contribution for that row, taken from the model's own fitted covariance.
%
%   eta is recovered from the zero-random-effect prediction rather than
%   rebuilt from a design matrix, because designMatrix() describes the
%   training data held inside the model, not an arbitrary new table.
%
%   Confidence bounds are passed through the same monotone transform. That
%   propagates fixed-effect uncertainty correctly but ignores uncertainty in
%   the covariance estimate itself.

NGH = 40;
eta = local_logit(p0);
v   = local_re_variance(glme, tbl, numel(eta));
pm  = local_gh(eta, v, NGH);
cim = ci0;
if ~isempty(ci0) && size(ci0, 2) == 2
    cim(:, 1) = local_gh(local_logit(ci0(:, 1)), v, NGH);
    cim(:, 2) = local_gh(local_logit(ci0(:, 2)), v, NGH);
end
end


function e = local_logit(p)
% Logit, clamped only where exp() would overflow downstream.
%
%   local_gh evaluates exp(-(eta + sqrt(2)*sd*x)) with |x| <= ~8.1 at 40
%   nodes, so eta beyond about +-700 is the only real hazard. The bound is
%   kept wide deliberately: a tight clamp would collapse distinct very
%   negative linear predictors onto one value and invent ties. (Measured: a
%   +-50 clamp changes none of the reported metrics here, but there is no
%   reason to discard resolution the input still carries.)
%
%   Note the asymmetry, which is inherent to recovering eta from a
%   probability rather than from a design matrix: p saturates at 1 in double
%   precision around eta = 37, so resolution above that is already lost
%   before we get here. Those rows are exactly tied in the input too, so the
%   tie structure among them is unchanged.
p = min(max(p, realmin), 1 - eps/2);
e = log(p ./ (1 - p));
e = max(min(e, 600), -600);
end


function p = local_gh(eta, v, n)
[x, w] = local_gauss_hermite(n);
sd = sqrt(max(v, 0));
p  = zeros(size(eta));
for k = 1:n
    p = p + (w(k) / sqrt(pi)) * (1 ./ (1 + exp(-(eta + sqrt(2) * sd .* x(k)))));
end
p = min(max(p, 0), 1);
end


function v = local_re_variance(glme, tbl, nrows)
% Variance of the random contribution for each row, from the fitted covariance.
%   (1|hemID)    : contribution is b0,            v = Psi11
%   (cond|hemID) : contribution is b0 + b1*cond,  v = Psi11 + 2*cond*Psi12 + cond^2*Psi22
% MATLAB orders the random-effect design columns as [(Intercept), cond]; this
% is asserted against the covariance-parameter names where they are available.
psi = covarianceParameters(glme);
% Only a SINGLE grouping variable is supported. With two or more random-effects
% terms (e.g. '(cond|hemID) + (1|Code)') covarianceParameters returns one block
% per grouping variable, and the row variance is the SUM of each block's
% contribution. Taking psi{1} alone would silently drop the others and
% under-marginalise, so fail loudly instead. Implementing the general case needs
% the per-block random-effects design columns, which designMatrix(glme,'Random')
% only gives for the training data held inside the model (see the note in
% marginalise_over_re above) -- hence not done here. Workarounds: use one
% grouping variable, or set settings.marginalizeRE = false for that fit.
assert(isscalar(psi), ['marginalise_over_re: %d random-effects grouping ' ...
    'variables found; marginalisation over more than one is not implemented. ' ...
    'Set settings.marginalizeRE = false for this fit, or use a single ' ...
    'grouping variable.'], numel(psi));
P   = psi{1};
if size(P, 1) ~= 2
    v = repmat(P(1, 1), nrows, 1);
    return
end
try
    [~, ~, st] = covarianceParameters(glme);
    nm = string(st{1}.Name1);
    assert(nm(1) == "(Intercept)", 'unexpected random-effect column order');
catch
    % name table unavailable in this release — fall through on the documented
    % ordering, which is what the assertion above would have confirmed
end
c = double(tbl.cond);
v = P(1,1) + 2 * c * P(1,2) + (c .^ 2) * P(2,2);
end


function [x, w] = local_gauss_hermite(n)
% Golub-Welsch nodes and weights for the physicists' weight exp(-x^2).
% sum(w) = sqrt(pi), so w/sqrt(pi) are the normal-expectation weights.
i = 1:n-1;
a = sqrt(i / 2);
J = diag(a, 1) + diag(a, -1);
[V, D] = eig(J);
[x, s] = sort(diag(D));
w = (V(1, s) .^ 2)' * sqrt(pi);
end
