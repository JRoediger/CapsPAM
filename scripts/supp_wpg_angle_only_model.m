% supp_wpg_angle_only_model.m
%
% WP-G / WP-A M2 rung: does electrode contact rotation angle ALONE predict
% empirical capsule (side-effect) thresholds? No PAM, no E-field, no biophysics
% -- just the geometric rotation angle computed in supp_wpg_orientation.m
% (contact facing direction vs. MNI anterior).
%
% Mirrors the primary model's exact validation discipline (run_looAnalysis.m /
% mdl_stats.m) so the numbers are directly comparable to the paper's headline
% postop metrics (AUC 0.97, COD 35.3%, MAE 0.59 mA, within-level ranking 84%):
%   - leave-one-patient-out CV
%   - row-level binomial GLME, sub-bin threshold interpolation + linear
%     calibration (reuses getinterpresults.m verbatim)
%   - AUC / COD / MAE / topBottomAccuracy_new computed identically
%
% Formula:  ClinAny ~ Amplitude*cosA + Amplitude*sinA
% (the angle analogue of the real model's ClinAny ~ cond*Amplitude + cond*PCAtract_1..4;
% no cond* prefix because this is inherently postop-only -- intraop test
% electrodes are not directional SenSight contacts, so angle is undefined
% for them. Ring contacts 1 and 8 are likewise excluded: no facing direction.)

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

%% 1. Load postop flat/overview tables (data source only -- PAM columns loaded but unused)
DATA_ROOT = 'F:\IC-PAM\OGER_Analyse\Data';
bids_root = 'G:\ICPAMv3backup\derivatives\leaddbs';

settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC        = 4;
settings.pamdata.Diam_load = 2:10;
settings.pamdata.Diam_run  = 2:10;
settings.pamdata.interp    = 'linear';
settings.threshintp    = true;
settings.threshcorrect = true;
settings.applypca = true;
settings.ncomp    = 4;
settings.SEtype = {"Kapsel", "(Kapsel)"};
settings.truncate = false;
settings.randomEffects = 'cond|hemID';   % primary model; definemdlfm degrades this to (1|hemID)
% on single-cohort runs, where cond has no within-cluster contrast.
settings.useemg = false;
settings.train  = 2;
settings.n.intra = 5054;
settings.n.post  = 2576;
settings.mdl.predictor = [{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

s_post = definemdlfm(setfield(settings, 'test', 0)); %#ok<SFLD>
[data, ~, overview] = loadpamdata(s_post);

fprintf('Loaded: %d flat rows, %d trajectories.\n', height(data), height(overview));

%% 2. Join rotation angle (same geometry as supp_wpg_orientation.m)
directional_idx = 2:7;
overview.angle_deg = nan(height(overview), 1);

patients = unique(overview.Code(overview.cond == 1), 'stable');
for i = 1:numel(patients)
    p = patients(i);
    recof = fullfile(bids_root, "sub-"+string(p), "reconstruction", ...
                     "sub-"+string(p)+"_desc-reconstruction.mat");
    if ~isfile(recof)
        warning('supp_wpg_angle_only_model: reconstruction missing for %s', p); continue
    end
    r = load(recof); reco = r.reco;
    facing = contact_facing_directions(reco.mni);

    rows_p = find(overview.Code == p & overview.cond == 1);
    for row = rows_p'
        switch string(overview.Side(row))
            case "right", side = 1;
            case "left",  side = 2;
            otherwise,    continue
        end
        if isempty(reco.mni.coords_mm{side}) || size(reco.mni.coords_mm{side}, 1) < 8
            continue
        end
        contactnum = str2double(string(overview.Contact(row)));
        if isnan(contactnum) || ~ismember(contactnum, directional_idx)
            continue
        end
        m        = reco.mni.markers(side);
        axis_vec = m.tail - m.head; axis_vec = axis_vec / norm(axis_vec);
        % mirrorLeft: pool left+right in a common anatomical convention --
        % see contact_rotation_angle.m header for why this is required.
        ang      = contact_rotation_angle(facing{side}, axis_vec, [], side == 2);
        overview.angle_deg(row) = ang(contactnum);
    end
end

% Broadcast angle down to the flat 14-row-per-trajectory table.
data.angle_deg = repelem(overview.angle_deg, 14, 1);

%% 3. Restrict to postop, directional contacts, valid angle
keepTraj = overview.cond == 1 & ismember(string(overview.Contact), string(2:7)) & ~isnan(overview.angle_deg);
keepData = repelem(keepTraj, 14, 1);

ov  = overview(keepTraj, :);
dat = data(keepData, :);

dat.cosA = cos(deg2rad(dat.angle_deg));
dat.sinA = sin(deg2rad(dat.angle_deg));

fprintf('Angle-only analysis set: %d trajectories (%d patients, %d rows).\n', ...
    height(ov), numel(unique(ov.Code)), height(dat));

%% 4. Leave-one-patient-out CV: ClinAny ~ Amplitude*cosA + Amplitude*sinA
% Same random-effects structure as every other rung, so the ablation is a
% fair comparison. Postop directional rows only, so (1|hemID).
fm = 'ClinAny ~ Amplitude*cosA + Amplitude*sinA + (1|hemID)';

dat.yhat(:)    = nan;
ov.yhat(:)     = nan;
ov.yhatRaw(:)  = nan;

pats  = unique(dat.Code, 'stable');
npats = numel(pats);

warning('off', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');

for i = 1:npats
    indtest_dat  = dat.Code == pats(i);
    indtrain_dat = dat.Code ~= pats(i);
    indtest_ov   = ov.Code  == pats(i);

    test  = dat(indtest_dat, :);
    train = dat(indtrain_dat, :);
    if ~height(test), continue; end

    glme = fitglme(train, fm, 'link', 'logit', 'distribution', 'Binomial', ...
        'FitMethod', 'Laplace');

    pred_data   = predict(glme, test);
    test.yhat   = pred_data;
    dat.yhat(indtest_dat) = pred_data;

    % Threshold: sub-bin interpolation (reuses getinterpresults.m verbatim --
    % it looks up coefficient names generically, so cosA/sinA/Amplitude work
    % exactly like PCAtract_k did in the real pipeline) + linear calibration.
    threshAmp_hat_raw = getinterpresults(100, glme, test, 0.5);

    train.yhat = predict(glme, train);
    threshAmp_hat_raw_train = getinterpresults(100, glme, train, 0.5);
    threshAmp_train = train.ClinDouble(1:14:end);
    valid = ~isnan(threshAmp_hat_raw_train) & ~isnan(threshAmp_train);
    lmcal = fitlm(threshAmp_hat_raw_train(valid), threshAmp_train(valid));
    threshAmp_hat_test = predict(lmcal, threshAmp_hat_raw);

    ov.yhat(indtest_ov)    = threshAmp_hat_test;
    ov.yhatRaw(indtest_ov) = threshAmp_hat_raw;
end
warning('on', 'all');

%% 5. Metrics -- computed identically to mdl_stats.m
[~, ~, ~, AUC] = perfcurve(dat.ClinAny, dat.yhat, 1);
COD  = getCoD(ov.yhat, ov.ClinAny);
resid = ov.yhat - ov.ClinAny;
MAE  = nanmean(abs(resid));
RMSE = sqrt(nanmean(resid.^2));
n_valid = sum(~isnan(resid));

fprintf('\n=== Angle-only model (rotation vs. anterior, no PAM) -- postop, LOOCV ===\n');
fprintf('AUC  : %.3f   [full model: 0.97]\n', AUC);
fprintf('COD  : %.1f%%  [full model: 35.3%%]\n', COD*100);
fprintf('MAE  : %.2f mA [full model: 0.59]\n', MAE);
fprintf('RMSE : %.2f mA\n', RMSE);
fprintf('n trajectories (valid threshold): %d / %d\n', n_valid, height(ov));

fprintf('\n=== Within-level ranking accuracy (dir_level; full model: 84%%) ===\n');
res_angle_full = topBottomAccuracy_new(ov, '1', 1);
disp(res_angle_full(strcmp(res_angle_full.contactMode, 'dir_level'), :));

%% 6. Final full-data model + predicted THRESHOLD vs. angle, with 95% CI.
% Refit on ALL directional postop rows (not per-fold) -- same "final model
% for interpretation" pattern run_all.m uses after its own LOOCV loop.
glme_final = fitglme(dat, fm, 'link', 'logit', 'distribution', 'Binomial', ...
    'FitMethod', 'Laplace');

% Calibration: same pattern as run_all.m section 7 (fit once on all training
% trajectories, mirroring the per-fold calibration used during LOOCV above).
train_all = dat;
train_all.yhat = predict(glme_final, train_all);
thresh_raw_all   = getinterpresults(100, glme_final, train_all, 0.5);
thresh_truth_all = train_all.ClinDouble(1:14:end);
validCal = ~isnan(thresh_raw_all) & ~isnan(thresh_truth_all);
cal_lm   = fitlm(thresh_raw_all(validCal), thresh_truth_all(validCal));

% Analytic threshold: for the logistic model logit(P) = b0 + b1*Amp + b2*cosA
% + b3*sinA + b4*Amp*cosA + b5*Amp*sinA, solving logit(P)=0 (P=0.5) for Amp
% at a FIXED angle is closed-form -- no need for getinterpresults' row search,
% since angle (unlike Amplitude) isn't sampled on a discrete grid in the data.
names  = glme_final.CoefficientNames;
beta   = glme_final.Coefficients.Estimate;
getB   = @(n) beta(strcmp(names, n));
idxB   = @(n) find(strcmp(names, n));

gridAngle = (0:2:360)';
cosG = cos(deg2rad(gridAngle));
sinG = sin(deg2rad(gridAngle));

threshold_from_beta = @(b) (-(b(idxB('(Intercept)')) + b(idxB('cosA'))*cosG + b(idxB('sinA'))*sinG)) ...
    ./ (b(idxB('Amplitude')) + b(idxB('Amplitude:cosA'))*cosG + b(idxB('Amplitude:sinA'))*sinG);

thresh_grid_raw = threshold_from_beta(beta);
thresh_grid = predict(cal_lm, thresh_grid_raw);

% 95% CI via parametric bootstrap on the fixed-effect coefficients (delta
% method would need the same nonlinear-ratio derivative; simulation is
% simpler and robust here since this is a supplementary visualization, not
% a formal inferential claim).
rng(42, 'twister');
nSim = 2000;
betaSim = mvnrnd(beta', glme_final.CoefficientCovariance, nSim);
threshSimAll = nan(nSim, numel(gridAngle));
for si = 1:nSim
    threshSimAll(si, :) = threshold_from_beta(betaSim(si, :)')';
end
threshSimAll = predict(cal_lm, threshSimAll(:));
threshSimAll = reshape(threshSimAll, nSim, numel(gridAngle));

% Discard degenerate solutions (denominator near zero -> threshold outside
% any plausible range) from both the point estimate and the CI.
plausible = @(x) x >= 0 & x <= 20;
thresh_grid(~plausible(thresh_grid)) = nan;
threshSimAll(~plausible(threshSimAll)) = nan;

gridThreshLo = prctile(threshSimAll, 2.5, 1)';
gridThreshHi = prctile(threshSimAll, 97.5, 1)';

fprintf('\nPredicted threshold vs. angle curve computed (final full-data model + full-sample calibration, n=%d rows).\n', ...
    height(dat));

%% 7. Full biophysical model's ranking table, for direct row-by-row comparison
% Reruns the real PAM+PCA postop LOOCV (same as supp_wpg_orientation.m step 2)
% purely to get its topBottomAccuracy_new table alongside the angle-only one.
fprintf('\n=== Running full biophysical model (PAM+PCA) LOOCV for table comparison ===\n');
[d_full, PAMload_full, ov_full] = loadpamdata(s_post);
[PAM_full, s_post2] = interpPAMdata(PAMload_full, s_post);
PAM_full = reshape(PAM_full, [], s_post2.pamdata.nrun)';
wPAM_full = ApplyDiamWeightPAM(PAM_full, s_post2);
[d_full, ov_full, glme_full, pcainfo_full] = run_looAnalysis(d_full, ov_full, s_post2, wPAM_full);
[stats_full, ~, ov_full] = mdl_stats(d_full, ov_full, s_post2);
res_full_model = topBottomAccuracy_new(ov_full, '1', 1);   % same fixed row order as res_angle_full

save(fullfile(repoRoot, 'supp_wpg_angle_only_model_results.mat'), ...
    'dat', 'ov', 'res_angle_full', 'res_full_model', 'AUC', 'COD', 'MAE', 'RMSE', ...
    'gridAngle', 'thresh_grid', 'gridThreshLo', 'gridThreshHi');
fprintf('\nSaved supp_wpg_angle_only_model_results.mat\n');
