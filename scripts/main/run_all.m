% run_all.m  —  Reproduce all paper numbers (NPJ Digital Medicine 2026)
%
% This script implements the full analysis pipeline described in the paper.
% It trains a multivariate logistic model that predicts whether a given
% stimulation amplitude at a given DBS contact will cause internal capsule
% side effects (Kapsel-type side effects: motor, speech, facial).
%
% The model uses Pathway Activation Profiles (PAM) simulated with OSS-DBS as
% predictors.  PAM quantifies what fraction (%) of corticospinal tract (CST)
% axons in each of 10 anatomical CST segments (CSTd_1 … CSTd_10) are
% activated at a given stimulation amplitude.  The 10 PAM features are
% compressed to 4 principal components to reduce multicollinearity.
%
% Two LOOCV runs (leave-one-patient-out) are performed:
%   Run 1  settings.test=0  →  test set = postop contacts   (cond==1)
%   Run 2  settings.test=1  →  test set = intraop contacts  (cond==0)
% Both runs train on all available data (intraop + postop, settings.train=2).
% The cond*predictor interaction in the model formula lets the model learn
% different dose-response slopes for intraop vs. postop.
%
% Data encoding used throughout:
%   cond = 0   intraoperative recording (during DBS implantation surgery)
%   cond = 1   postoperative recording  (chronic programming 1–3 months later)
%   ClinAny    binary: 1 = side effect present at this amplitude, 0 = absent
%   ClinDouble continuous threshold estimate [mA] where SE first appeared
%
% Usage:
%   cd <repo-root>
%   run setupPath
%   run scripts/run_all
%
% Expected output, with the default settings below (the revision's primary
% model, settings.randomEffects='cond|hemID'). Values in [brackets] are the
% originally published fixed-effects numbers, reproducible by setting
% settings.randomEffects='none':
%   Postop test  — AUC 0.973 [0.97], COD 38.3% [35.3%], MAE 0.59 mA [0.59]
%   Intraop test — AUC 0.946 [0.95], COD 31.6% [30.9%], MAE 0.83 mA [0.84]
%   Contact-level accuracy, identifying the LOWEST-threshold (safest)
%     contact, as all / dir / level / dir+level:
%     54.5% / 59.1% / 45.5% / 86.4%   [50% / 59% / 45% / 84%]
%   Back-projection: peak at CST segment VIII or IX
%
% The random-effects change leaves the interpretation intact: of the four
% accuracies above two improve and two are identical, and no metric crosses
% significance in either direction (level/bottom stays non-significant at
% p=0.055 under both models).

clearvars; close all; clc;

%% 0. Path + reproducibility seed
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));   % idempotent; safe to re-run
rng(42, 'twister');   % fixed seed for the bootstrap CIs in topBottomAccuracy_new
                      % (the only stochastic step — loadpamdata, applypcaonpam,
                      %  run_looAnalysis and fitglme are all deterministic).

%% 1. Data paths  ←  CONFIGURE FOR YOUR SYSTEM
DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
% pth_clindata: root folder containing one sub-folder per patient with
%               CRF_<patientID>.xlsx (clinical research form, HFS sheet)
settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
% pth_pamdata: folder with pre-computed OSS-DBS PAM tables named
%              IntraOP_PA_CC4_comb_<diam>.mat and PostOP_PA_CC4_comb_<diam>.mat
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');

%% 2. Fixed model settings (do not change except where noted below)
% Cole-Cole-4 conductivity model
settings.pamdata.CC        = 4;

% OSS-DBS simulates axon activation at discrete diameters 2–10 µm.
% Diam_load: diameters present in the .mat files.
% Diam_run : diameters used for the weighted sum (same grid here).
settings.pamdata.Diam_load = 2:10;
settings.pamdata.Diam_run  = 2:10;
settings.pamdata.interp    = 'linear';   % interpolation method across diameters

% threshintp:    use 100-step linear interpolation within each 0.5 mA bin
%                to obtain sub-bin threshold precision (see getinterpresults.m)
% threshcorrect: apply a linear calibration to predicted thresholds using the
%                training-set ground truth (corrects for systematic bias)
settings.threshintp    = true;
settings.threshcorrect = true;

% applypca: reduce the 10 correlated CSTd PAM features to ncomp=4 orthogonal
%           principal components before entering them into the GLME.
%           4 PCs were selected by scree plot (see Methods).
settings.applypca = true;
settings.ncomp    = 4;

% SEtype: only Kapsel-type side effects (internal capsule, motor/speech/face)
%         are used as the binary outcome.  Other side effect types (e.g.
%         sensory, psychiatric) are treated as NaN (not limiting for IC).
settings.SEtype = {"Kapsel", "(Kapsel)"};
% settings.SEtype = {"Kapsel", "(Kapsel)", "Dysarthrie"};

% truncate: sensitivity analysis (revision). false (default) reproduces
%           the paper's primary outcome coding exactly. true switches to
%           the discrete-time hazard / "actually observed responses only"
%           coding: only the true crossing amplitude per responder is
%           positive, untested suprathreshold steps are censored (NaN)
%           rather than imputed. See src/utils/truncate_suprathreshold.m
%           and the revision analysis notes (WP-B/WP-D summary, not part of the repository).
settings.truncate = false;

% randomEffects: 'cond|hemID' (DEFAULT since the revision) is the primary
%                model: a condition-specific random intercept and slope per
%                electrode, which answers the reviewers' point about the
%                hierarchical structure of the data. 'none' reproduces the
%                originally published fixed-effects-only model and is what
%                the pre-revision numbers were computed with; '1|hemID' is
%                the simpler alternative, found to mis-specify the postop
%                cohort under pooled training, and is not recommended.
%                Changing this rebases every headline number, so the
%                Expected output above assumes the default.
%                See src/utils/definemdlfm.m and
%                the revision analysis notes (WP-B/WP-D summary, not part of the repository).
settings.randomEffects = 'cond|hemID';

% marginalizeRE: correction added in the revision (WP-E). DEFAULT TRUE.
%                With random effects present, predictions for held-out rows
%                integrate the logistic over the fitted random-effects
%                distribution (Gauss-Hermite) instead of evaluating it at
%                ZERO. The zero-effect prediction gives the probability for
%                an average electrode, which under a non-linear link is not
%                the average probability across electrodes; it is the wrong
%                quantity for a new patient and depresses the calibration
%                slope (0.57 vs 0.91 postop).
%                Thresholds, COD, MAE and contact ranking are EXACTLY
%                unchanged -- measured bit-identical across all 32 ablation
%                cells on 8 Oct 2026 (max |d threshold| = 0.000e+00).
%                Pooled AUC shifts <1e-3 for PAM and up to 7e-3 for the
%                amplitude-only baseline, because each fold marginalises
%                with its own covariance; Brier and calibration are what
%                move. Set false only to reproduce captures made before
%                8 Oct 2026. ACTIVE here, since the default
%                randomEffects='cond|hemID' fits random effects to
%                integrate over. See
%                src/modeling/run_looAnalysis.m (marginalise_over_re).
settings.marginalizeRE = true;

% useemg: switch from clinically observed thresholds to EMG-derived thresholds.
%         false → paper configuration (clinical thresholds, filtered by SEtype).
%         true  → uses PatTable.emg_any (intraop) and
%                 clindata.mA_thresh_EMG_HFSany (postop).  The SEtype filter is
%                 bypassed because EMG thresholds are motor-specific by design.
settings.useemg = false;

% train=2 train on ALL data (both intraop and postop)
settings.train  = 2;

% Pre-allocated array sizes (total rows before NaN removal and exclusions).
% Each patient×hemisphere×contact contributes 14 rows (0.5–7.0 mA in 0.5 mA steps).
settings.n.intra = 5054;
settings.n.post  = 2576;

% Raw predictors before PCA: stimulation Amplitude (mA) + 10 CST-segment PAM values.
% After PCA, the 10 CSTd features are replaced by PCAtract_1 … PCAtract_4.
settings.mdl.predictor = [{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% 3. Run 1 — test=0 (postop), train=both
% test=0 → indtest selects rows where cond~=0, i.e. cond==1 (postop).
% These are the held-out rows; the model is evaluated on how well it predicts
% postoperative thresholds using both intraop and postop training data.
fprintf('\n=== RUN 1: train=both, test=0 (postop) ===\n');
s_post = definemdlfm(setfield(settings, 'test', 0)); %#ok<SFLD>

% Load PAM tables and clinical thresholds; build the flat data table and
% the per-trajectory overview table (see loadpamdata.m for data conventions).
[d_post, PAMload_post, ov_post] = loadpamdata(s_post);

% Interpolate PAM across the diameter grid; reshape from
% (n_rows × n_pred × n_diam) to (n_diam × n_rows) for weighting.
[PAM_post,  s_post]  = interpPAMdata(PAMload_post, s_post);
PAM_post = reshape(PAM_post, [], s_post.pamdata.nrun)';

% Apply Firmin et al. 2014 axon-diameter histogram to compute a single
% diameter-weighted PAM per row (see ApplyDiamWeightPAM.m).
[wPAM_post] = ApplyDiamWeightPAM(PAM_post, s_post);

[d_post, ov_post, glme_post, pcainfo_post] = run_looAnalysis(d_post, ov_post, s_post, wPAM_post);

% Compute AUC, COD (R²), MAE and directional accuracy metrics.
[stats_post, ~, ov_post] = mdl_stats(d_post, ov_post, s_post);

% Contact-level top/bottom accuracy: does the model correctly identify which
% contact on an electrode has the lowest (safest) or highest threshold?
res_post = topBottomAccuracy_new(ov_post, '1', 1);

%% 4. Run 2 — test=1 (intraop), train=both
% test=1 → indtest selects rows where cond~=1, i.e. cond==0 (intraop).
% Evaluates whether the model (trained on both conditions) can predict
% intraoperative thresholds — the clinically relevant real-time use case.
fprintf('\n=== RUN 2: train=both, test=1 (intraop) ===\n');
s_intra = definemdlfm(setfield(settings, 'test', 1)); %#ok<SFLD>
[d_intra, PAMload_intra, ov_intra] = loadpamdata(s_intra);
[PAM_intra, s_intra] = interpPAMdata(PAMload_intra, s_intra);
PAM_intra = reshape(PAM_intra, [], s_intra.pamdata.nrun)';
[wPAM_intra] = ApplyDiamWeightPAM(PAM_intra, s_intra);
[d_intra, ov_intra, glme_intra, pcainfo_intra] = run_looAnalysis(d_intra, ov_intra, s_intra, wPAM_intra);
[stats_intra, ~, ov_intra] = mdl_stats(d_intra, ov_intra, s_intra);

%% 5. Back-projection onto CST segments
% The GLME operates in PCA space (4 components).  To interpret which
% anatomical CST segments drive predictions, we back-project the effective
% PCA coefficients onto the original 10-segment space using the Delta Method
% for confidence intervals.  cond_val=1 evaluates the postop condition.
% See backproject_glme_cond.m for the Delta Method derivation.
[bt_post, ~, ci_post, ~] = backproject_glme_cond(glme_post, pcainfo_post.coeff, 1);

% CSTd segments are numbered from distal (segment 1) to proximal (segment 10)
% in the raw coefficient vector.  flipud converts to the anatomical convention
% used in the paper figures (proximal = I → distal = X).
[~, peakSeg] = max(abs(flipud(bt_post)));

%% 6. Paper metrics summary
fprintf('\n');
fprintf('==========================================\n');
fprintf('  PAPER METRICS SUMMARY\n');
fprintf('==========================================\n');
fprintf('\n  test=0 / postop  (train=both)\n');
fprintf('  AUC : %.3f   [published: 0.97]\n', stats_post.AUC);
fprintf('  COD : %.1f%%  [published: 35.3%%]\n', stats_post.R2 * 100);
fprintf('  MAE : %.2f mA [published: 0.59]\n',  stats_post.MAE);
fprintf('\n  test=1 / intraop (train=both)\n');
fprintf('  AUC : %.3f   [published: 0.95]\n', stats_intra.AUC);
fprintf('  COD : %.1f%%  [published: 30.9%%]\n', stats_intra.R2 * 100);
fprintf('  MAE : %.2f mA [published: 0.84]\n',  stats_intra.MAE);
fprintf('\n  Contact-level accuracy (postop, n=1)\n');
fprintf('  Safest-contact (bottom) accuracies in res_post above; expected 54.5%%, 59.1%%, 45.5%%, 86.4%%  [published: 50%%, 59%%, 45%%, 84%%]\n');
fprintf('\n  Back-projection peak segment: %d\n', peakSeg);
fprintf('  [published: VIII or IX = 8 or 9]\n');
fprintf('==========================================\n\n');

%% 7. Fit threshold-calibration linear model on the full training set
% Mirrors the per-fold calibration applied during LOOCV in predict_thresholds,
% but is fit once on all training trajectories so it can be applied at
% inference time for new (unseen) patients.  Only 2 parameters (slope +
% intercept), so no overfitting concern with ~500 trajectories.
train_all       = d_post(d_post.cond ~= s_post.train, :);  % train=2 → all rows
train_all.yhat  = predict(glme_post, train_all, 'Conditional', 0);
thresh_raw      = getinterpresults(100, glme_post, train_all, 0.5);
thresh_truth    = train_all.ClinDouble(1:14:end);
valid           = ~isnan(thresh_raw) & ~isnan(thresh_truth);
cal_lm          = fitlm(thresh_raw(valid), thresh_truth(valid));
fprintf('cal_lm: intercept = %.3f, slope = %.3f, R² = %.3f, n = %d\n', ...
        cal_lm.Coefficients.Estimate(1), cal_lm.Coefficients.Estimate(2), ...
        cal_lm.Rsquared.Ordinary, sum(valid));

%% 8. Save trained model — COMPACT form (no embedded training data)
% glme_post is fitted on ALL data (train=2 → cond~=2 = all rows).
% glme_intra uses the same training set and yields identical coefficients;
% we save only one.
%
% A GeneralizedLinearMixedModel object embeds the full training table in
% glme.Variables (here: 7392 rows, 42 patient pseudo-IDs, raw clinical
% thresholds).  The shipped trained_model.mat must NOT contain individual-
% patient data per the manuscript's Data availability statement, so we
% extract the inference-relevant components into a flat struct:
%   - glme_coef / glme_coef_names / glme_cov  — fixed-effect estimates,
%     name vector and covariance matrix (sufficient for predict and CIs)
%   - pca_coeff / pca_mu                       — PCA basis from training
%   - cal_lm_coef                              — [intercept; slope] of the
%     threshold calibration model (LinearModel objects also embed their
%     fit data, so we keep only the two coefficients)
%   - metadata                                 — version, cohort sizes, dates
trained_model.glme_coef       = glme_post.Coefficients.Estimate(:);
trained_model.glme_coef_names = glme_post.CoefficientNames(:);
trained_model.glme_cov        = glme_post.CoefficientCovariance;
trained_model.pca_coeff       = pcainfo_post.coeff;       % 10 × ncomp loading matrix
trained_model.pca_mu          = pcainfo_post.mu;          % 1 × 10 mean vector
trained_model.cal_lm_coef     = cal_lm.Coefficients.Estimate(:);   % [intercept; slope]
%   - re_cov / re_cov_names / marginalizeRE  — random-effects covariance of
%     the (cond|hemID) term and the prediction convention. predict_core needs
%     the covariance to integrate over a new patient's unknowable electrode
%     deviation; without it, it would evaluate the random effect at zero and
%     return the too-extreme probabilities that gave a calibration slope of
%     0.57 instead of 0.91 (WP-E). Rows/cols follow covarianceParameters:
%     [(Intercept), cond]. A 2x2 matrix carries no patient data.
if s_post.hasRandomEffects
    psi_post = covarianceParameters(glme_post);
    trained_model.re_cov       = psi_post{1};
    trained_model.re_cov_names = {'(Intercept)', 'cond'};
else
    trained_model.re_cov       = [];
    trained_model.re_cov_names = {};
end
trained_model.marginalizeRE   = s_post.marginalizeRE;
trained_model.metadata        = struct( ...
    'model_version',      '1.2', ...
    'training_n_intraop', sum(ov_post.cond == 0), ...
    'training_n_postop',  sum(ov_post.cond == 1), ...
    'cohort',             'Charite Berlin', ...
    'creation_date',      datestr(now), ...
    'matlab_version',     'R2024a', ...
    'license',            'PolyForm-Noncommercial-1.0.0', ...
    'note',               'Compact form — no embedded training data.');
save(fullfile(repoRoot, 'models', 'trained_model.mat'), '-struct', 'trained_model', '-v7.3');
fprintf('trained_model.mat saved (compact form, no patient data).\n');
