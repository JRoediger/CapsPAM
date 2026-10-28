function [prob, threshold] = predict_core(wPAM, amplitude, model, cond)
% predict_core  Predict side-effect probability curve and threshold for one trajectory.
%
%   Applies the saved PCA transform and the trained logistic model to a new
%   diameter-weighted PAM profile.  This is the inference path for a patient
%   not seen during training and mirrors what run_looAnalysis does inside
%   each LOOCV fold for the test patient — including, since model v1.2, the
%   integration over the random effect described below.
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
%     model.re_cov          (2 × 2)  covariance of the (cond|hemID) random
%                                    effect, rows/cols [(Intercept), cond]
%                                    (v1.2+; optional)
%     model.marginalizeRE   logical  prediction convention (v1.2+; optional,
%                                    treated as true when re_cov is present)
%
%   ── Integrating over the random effect ───────────────────────────────
%   The primary model carries a condition-specific random effect per
%   electrode.  For a new patient that effect is unknowable, so the
%   probability reported is the AVERAGE over its fitted distribution, not
%   the probability for an electrode whose effect happens to be zero.  Under
%   a logistic link those differ: the zero-effect curve is steeper, and
%   reporting it gives probabilities that are systematically too extreme
%   (calibration slope 0.57 instead of 0.91; see the paper's Suppl. Fig. 7).
%   The integral is evaluated by 40-node Gauss–Hermite quadrature against the
%   per-condition variance  Psi11 + 2*cond*Psi12 + cond^2*Psi22.  This is the
%   same computation as marginalise_over_re in run_looAnalysis.
%
%   The THRESHOLD is unaffected: it is read where the probability crosses
%   0.5, which is a fixed point of the transform, and interp_threshold below
%   recomputes the crossing from the fixed-effect coefficients regardless.
%
%   A model file without re_cov (v1.1 and earlier) falls back to the
%   zero-effect prediction with a warning.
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

% Probability: integrate over the electrode random effect when the model
% carries its covariance (v1.2+); otherwise fall back to the zero-effect
% prediction, which is too extreme (see header).
use_marg = isfield(model, 're_cov') && ~isempty(model.re_cov) && ...
           (~isfield(model, 'marginalizeRE') || model.marginalizeRE);
if use_marg
    P = model.re_cov;
    c = double(cond);
    v = P(1,1) + 2*c*P(1,2) + c^2*P(2,2);     % variance of b0 + b1*cond
    prob = marginalise_eta(eta, v);
else
    if ~isfield(model, 're_cov') || isempty(model.re_cov)
        warning('predict_core:noRandomEffectCov', ...
            ['trained_model has no random-effects covariance (pre-v1.2); ' ...
             'probabilities are evaluated at a zero random effect and will be ' ...
             'too extreme. Thresholds are unaffected.']);
    end
    prob = 1 ./ (1 + exp(-eta));
end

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


function p = marginalise_eta(eta, v)
% Population-average probability  E_b[ logistic(eta + b) ],  b ~ N(0, v),
% by 40-node Gauss–Hermite quadrature.  Identical to run_looAnalysis's
% marginalise_over_re so that CapsulePredictor and the paper's LOOCV
% predictions are on the same basis.
[x, w] = gauss_hermite(40);
sd = sqrt(max(v, 0));
p  = zeros(size(eta));
for k = 1:numel(x)
    p = p + (w(k) / sqrt(pi)) * (1 ./ (1 + exp(-(eta + sqrt(2) * sd * x(k)))));
end
p = min(max(p, 0), 1);
end


function [x, w] = gauss_hermite(n)
% Golub–Welsch nodes and weights for the physicists' weight exp(-x^2);
% sum(w) = sqrt(pi), so w/sqrt(pi) are the normal-expectation weights.
i = 1:n-1;
a = sqrt(i / 2);
J = diag(a, 1) + diag(a, -1);
[V, D] = eig(J);
[x, s] = sort(diag(D));
w = (V(1, s) .^ 2)' * sqrt(pi);
end
