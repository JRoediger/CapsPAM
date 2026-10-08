% supp_combined_distance_angle.m
%
% Does combining the 10-segment PLIC distance feature with the rotation
% angle feature improve on either alone? Three model variants, fit on the
% EXACT SAME row population and LOOCV folds (postop, directional contacts
% 2-7 only -- the intersection where both features are defined: angle has
% no meaning for ring contacts 1/8 or for intraop's single-contact
% trajectories), so any metric differences reflect the features themselves,
% not population/sample-size differences between the two source analyses.
%
%   Distance : ClinAny ~ Amplitude*PCAdist_1 + ... + Amplitude*PCAdist_4
%   Angle    : ClinAny ~ Amplitude*cosA + Amplitude*sinA
%   Combined : both sets of terms together
%
% Joins two existing checkpoints from earlier sessions:
%   supp_wpa_distance_features.mat   (scripts/supp_wpa_distance_to_plic.m)
%   supp_wpg_orientation_results.mat (scripts/supp_wpg_orientation.m)
% rather than recomputing either feature from scratch.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

%% 1. Load and join the two feature sets
s1 = load(fullfile(repoRoot, 'supp_wpa_distance_features.mat'));    % data (flat), with dist_1..10
s2 = load(fullfile(repoRoot, 'supp_wpg_orientation_results.mat'));  % post (overview-level), with angle_deg

distSegCols = arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false);

data = s1.data;
data.Code = string(data.Code); data.Side = string(data.Side); data.Contact = string(data.Contact);

angleTbl = s2.post(:, {'Code','Side','Contact','angle_deg'});
angleTbl.Code = string(angleTbl.Code); angleTbl.Side = string(angleTbl.Side); angleTbl.Contact = string(angleTbl.Contact);

keyData  = strcat(data.Code, "_", data.Side, "_", data.Contact);
keyAngle = strcat(angleTbl.Code, "_", angleTbl.Side, "_", angleTbl.Contact);
[tf, loc] = ismember(keyData, keyAngle);
data.angle_deg = nan(height(data), 1);
data.angle_deg(tf) = angleTbl.angle_deg(loc(tf));

%% 2. Restrict to postop, directional contacts (2-7), valid distance AND angle
keep = data.cond == 1 & ismember(data.Contact, string(2:7)) & ~isnan(data.angle_deg) & ~isnan(data.distWhole);
for k = 1:10
    keep = keep & ~isnan(data.(distSegCols{k}));
end
dat = data(keep, :);
dat.cosA = cos(deg2rad(dat.angle_deg));
dat.sinA = sin(deg2rad(dat.angle_deg));

ov = dat(1:14:end, {'Code','Side','Contact','cond','hemID','ClinDouble'});
ov.ClinAny = ov.ClinDouble;   % overview.ClinAny convention = continuous threshold

fprintf('Combined dataset: %d trajectories (%d patients), %d flat rows.\n', ...
    height(ov), numel(unique(ov.Code)), height(dat));

% Quick redundancy check (per the open question in memory): how correlated
% are the distance and angle features? Circular-linear correlation of angle
% vs. each distance PC1-equivalent (simple whole-PLIC distance is enough
% for a first look).
[rho_cos, p_cos] = corr(dat.distWhole, cos(deg2rad(dat.angle_deg)));
[rho_sin, p_sin] = corr(dat.distWhole, sin(deg2rad(dat.angle_deg)));
fprintf('Redundancy check: corr(distWhole, cosA) = %.3f (p=%.3f), corr(distWhole, sinA) = %.3f (p=%.3f)\n', ...
    rho_cos, p_cos, rho_sin, p_sin);

%% 3. Three-way LOOCV comparison
ncomp = 4;
settingsPCA.ncomp = ncomp;

pats = unique(dat.Code, 'stable');
models = struct('name', {'dist','angle','comb'}, ...
    'fm', {'ClinAny ~ Amplitude*PCAdist_1+Amplitude*PCAdist_2+Amplitude*PCAdist_3+Amplitude*PCAdist_4', ...
           'ClinAny ~ Amplitude*cosA+Amplitude*sinA', ...
           'ClinAny ~ Amplitude*PCAdist_1+Amplitude*PCAdist_2+Amplitude*PCAdist_3+Amplitude*PCAdist_4+Amplitude*cosA+Amplitude*sinA'});

for m = 1:numel(models)
    dat.(['yhat_' models(m).name]) = nan(height(dat), 1);
    ov.(['yhat_' models(m).name])  = nan(height(ov), 1);
end

warning('off', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');
for i = 1:numel(pats)
    indtest  = dat.Code == pats(i);
    indtrain = dat.Code ~= pats(i);
    indtest_ov = ov.Code == pats(i);
    if ~any(indtest), continue; end

    % Refit distance PCA on training rows only (leakage prevention), project all rows.
    distMatAll = table2array(dat(:, distSegCols));
    wPAMpca = applypcaonpam(distMatAll, settingsPCA, indtrain);
    for k = 1:ncomp
        dat.(sprintf('PCAdist_%d', k)) = wPAMpca(:, k);
    end

    for m = 1:numel(models)
        [yhat_row, yhat_traj] = fit_predict_fold(dat(indtrain,:), dat(indtest,:), models(m).fm);
        dat.(['yhat_' models(m).name])(indtest) = yhat_row;
        ov.(['yhat_' models(m).name])(indtest_ov) = yhat_traj;
    end
end
warning('on', 'all');

%% 4. Metrics for all three
fprintf('\n%-10s %8s %8s %8s %10s\n', 'Model', 'AUC', 'COD', 'MAE', 'dir_level bottom');
results = struct();
for m = 1:numel(models)
    yh_row  = dat.(['yhat_' models(m).name]);
    yh_traj = ov.(['yhat_' models(m).name]);
    [~, ~, ~, auc] = perfcurve(dat.ClinAny, yh_row, 1);
    cod = getCoD(yh_traj, ov.ClinAny);
    mae = nanmean(abs(yh_traj - ov.ClinAny));

    ovRank = ov;
    ovRank.yhat = yh_traj;
    ovRank.Contact = categorical(ovRank.Contact);
    resRank = topBottomAccuracy_new(ovRank, '1', 1);
    dl = resRank(strcmp(resRank.contactMode, 'dir_level') & strcmp(resRank.mode, 'bottom'), :);

    fprintf('%-10s %8.3f %7.1f%% %6.2f mA %8.1f%% (p=%.2g)\n', models(m).name, auc, cod*100, mae, dl.acc_pct, dl.pval);
    results.(models(m).name) = struct('AUC', auc, 'COD', cod, 'MAE', mae, 'ranking', resRank);
end

save(fullfile(repoRoot, 'supp_combined_distance_angle_results.mat'), 'dat', 'ov', 'results', 'rho_cos', 'rho_sin');
fprintf('\nSaved supp_combined_distance_angle_results.mat\n');


%% ---- local helper: fit one fold, return row- and trajectory-level predictions ----
function [yhat_row, yhat_traj] = fit_predict_fold(train, test, fm)
glme = fitglme(train, fm, 'link', 'logit', 'distribution', 'Binomial');
yhat_row = predict(glme, test);
test.yhat = yhat_row;

threshAmp_hat_raw = getinterpresults(100, glme, test, 0.5);

train.yhat = predict(glme, train);
threshAmp_hat_raw_train = getinterpresults(100, glme, train, 0.5);
threshAmp_train = train.ClinDouble(1:14:end);
valid = ~isnan(threshAmp_hat_raw_train) & ~isnan(threshAmp_train);
lmcal = fitlm(threshAmp_hat_raw_train(valid), threshAmp_train(valid));
yhat_traj = predict(lmcal, threshAmp_hat_raw);
end
