function [prob, threshold] = predict_core(wPAM, amplitude, model, cond)
% predict_core  Predict side-effect probability curve and threshold for one trajectory.
%
%   Applies the saved PCA transform and the trained logistic model to a new
%   diameter-weighted PAM profile.  This is the inference path for a patient
%   not seen during training and mirrors what run_looAnalysis does inside
%   each LOOCV fold for the test patient.
%
%   ── Compact model schema ─────────────────────────────────────────────
%   trained_model.mat is stored in a compact form that does NOT embed the
%   raw training data (per Data availability in README).  The relevant
%   fields are:
%     model.glme_coef       (p × 1)  fixed-effect coefficient estimates
%     model.glme_coef_names (p × 1)  cell array of coefficient names
%                                    (e.g. '(Intercept)', 'cond', 'Amplitude',
%                                    'cond:Amplitude', 'PCAtract_1',
%                                    'cond:PCAtract_1', ...)
%     model.glme_cov        (p × p)  covariance of the fixed-effect estimates
%     model.pca_coeff       (10 × ncomp)  PCA loading matrix
%     model.pca_mu          (1 × 10)     PCA mean vector
%     model.cal_lm_coef     (2 × 1)  [intercept; slope] of the threshold
%                                    calibration linear model (optional)
%
%   ── Threshold calibration ────────────────────────────────────────────
%   When wPAM has the standard 14-row layout (0.5..7 mA in 0.5 mA steps) AND
%   model.cal_lm_coef is present, the threshold is computed via predictor-space
%   interpolation (100 sub-steps) and then linearly calibrated — matching the
%   per-fold pipeline that produces the paper MAE numbers.  For non-standard
%   amplitude grids OR if the calibration coefficients are absent, the
%   threshold is the raw probability-space crossing at P = 0.5 (uncalibrated).
%
%   Inputs
%     wPAM      - (n_amp × 10) diameter-weighted PAM matrix, values in %
%     amplitude - (n_amp × 1) stimulation amplitudes in mA
%     model     - struct loaded from trained_model.mat (see schema above)
%     cond      - scalar: 0 = intraoperative, 1 = postoperative
%
%   Outputs
%     prob      - (n_amp × 1) predicted P(side effect) at each amplitude
%     threshold - calibrated amplitude at P = 0.5 in mA (NaN if never reached)

amplitude = amplitude(:);
n         = length(amplitude);

% Project PAM onto the PCA space from training (prevents basis mismatch).
pam_pc = bsxfun(@minus, wPAM, model.pca_mu) * model.pca_coeff;

% Build the design matrix in the order of model.glme_coef_names and compute
% the linear predictor.
X    = build_design(model.glme_coef_names, cond, amplitude, pam_pc);
eta  = X * model.glme_coef;
prob = 1 ./ (1 + exp(-eta));

% Threshold: predictor-space interpolation + cal_lm if standard 14-row grid,
% otherwise raw probability-space crossing.
is_std_grid = (n == 14) && all(abs(amplitude - (0.5:0.5:7)') < 1e-9);
has_cal_lm  = isfield(model, 'cal_lm_coef') && numel(model.cal_lm_coef) == 2;

if is_std_grid && has_cal_lm
    threshold_raw = interp_threshold(model.glme_coef, model.glme_coef_names, ...
                                     cond, amplitude, pam_pc, prob, 100, 0.5);
    threshold = model.cal_lm_coef(1) + model.cal_lm_coef(2) * threshold_raw;
else
    cross = find(prob >= 0.5, 1, 'first');
    if isempty(cross)
        threshold = NaN;
    elseif cross == 1
        threshold = amplitude(1);
    else
        x1 = amplitude(cross-1); y1 = prob(cross-1);
        x2 = amplitude(cross);   y2 = prob(cross);
        threshold = x1 + (0.5 - y1) * (x2 - x1) / (y2 - y1);
    end
end
end


function X = build_design(coef_names, cond, amplitude, pam_pc)
% Build the design matrix column-by-column from the coefficient name list.
% Supports terms: '(Intercept)', 'cond', 'Amplitude', 'PCAtract_<k>', and
% any colon-separated interaction of those (e.g. 'cond:PCAtract_3').
n = length(amplitude);
p = length(coef_names);
X = ones(n, p);
for j = 1:p
    name = coef_names{j};
    if strcmp(name, '(Intercept)')
        continue;   % column already 1s
    end
    parts = strsplit(name, ':');
    v = ones(n, 1);
    for k = 1:numel(parts)
        v = v .* eval_term(parts{k}, cond, amplitude, pam_pc);
    end
    X(:, j) = v;
end
end


function v = eval_term(name, cond, amplitude, pam_pc)
n = length(amplitude);
if strcmp(name, 'cond')
    v = double(cond) * ones(n, 1);
elseif strcmp(name, 'Amplitude')
    v = amplitude;
elseif startsWith(name, 'PCAtract_')
    k = str2double(name(10:end));
    v = pam_pc(:, k);
else
    error('predict_core:unknownTerm', 'Unknown predictor term "%s".', name);
end
end


function thresh_raw = interp_threshold(beta, coef_names, cond, amps, pam_pc, prob, ninterp, t)
% Sub-bin threshold by predictor-space linear interpolation between the two
% flanking amplitudes that straddle the t = 0.5 probability crossing.
% Mirrors getinterpresults but operates on the compact model.

cross = find(prob >= t, 1, 'first');
if isempty(cross)
    thresh_raw = NaN;
    return;
elseif cross == 1
    thresh_raw = amps(1);
    return;
end

% Linear interpolation of amplitude and PCs between the flanking rows.
w           = linspace(0, 1, ninterp)';
amps_interp = (1 - w) * amps(cross-1) + w * amps(cross);
pam_interp  = (1 - w) * pam_pc(cross-1, :) + w * pam_pc(cross, :);

X_interp    = build_design(coef_names, cond, amps_interp, pam_interp);
eta_interp  = X_interp * beta;
prob_interp = 1 ./ (1 + exp(-eta_interp));

[~, pind]   = min(abs(prob_interp - t));
thresh_raw  = amps_interp(pind);
end
