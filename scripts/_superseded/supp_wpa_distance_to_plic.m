% supp_wpa_distance_to_plic.m
%
% WP-A M1 rung ("naive geometry"): does Euclidean distance from a contact
% centroid to the PLIC predict capsule side-effect thresholds as well as
% the biophysical PAM activation? No E-field, no axon model -- just
% nearest-fiber distance.
%
% Two variants, both postop-only (intraop test electrodes are a different
% trajectory type, not the permanent directional lead the reconstruction/
% distance geometry applies to):
%   Model A - single feature: distance to the WHOLE PLIC (all 10 segments
%             pooled, i.e. the nearest point across all 1000 streamlines).
%             ClinAny ~ Amplitude*distWhole, manual LOOCV (mirrors
%             supp_wpg_angle_only_model.m's pattern).
%   Model B - 10 features: distance to EACH of the 10 PLIC segments
%             separately, PCA-compressed exactly like the real model
%             (applypca=true, ncomp=4). Reuses run_looAnalysis.m /
%             mdl_stats.m / topBottomAccuracy_new.m unchanged -- the
%             distance matrix is passed in the same (n_rows x 10) slot
%             the diameter-weighted PAM matrix normally occupies.
%
% ── Segment definition (see project memory) ───────────────────────────────
% The 10 CSTd/PLIC segments are NOT spatial slabs along the tract's course.
% Each is 100 whole streamlines (full cortex-to-peduncle length), grouped by
% each streamline's mean position AT STN HEIGHT ONLY (divide_tract.m,
% manuscript Methods 4.5), then keeping the entire streamline. Per the
% user's explicit choice, distance search uses the FULL streamline length
% (not restricted back to the STN-height band that defined the grouping).
%
% ── Space consistency ──────────────────────────────────────────────────
% Tracts are warped to native space via D:\StimFit_v2\Helpers\warp_tracts_to_native.m
% (see warp_all_plic_segments_to_native.m), which lands in the SAME
% pre-brainshift-correction space as reco.scrf.coords_mm (verified earlier
% to ~3 micron precision). Contact centroids therefore MUST come from
% reco.scrf, not reco.native, to stay in a consistent space -- brainshift
% correction was deliberately deferred, not applied here.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

%% 1. Load postop flat/overview tables (scaffolding only -- PAM columns loaded but unused)
DATA_ROOT = 'F:\IC-PAM\OGER_Analyse\Data';
bids_root = 'G:\ICPAMv3backup\derivatives\leaddbs';
plic_dir  = 'F:\IC-PAM\OGER_Analyse\Data\AysuTract\Sahin_CST\Sahin_CST';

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

post_ov = overview(overview.cond == 1, :);
fprintf('Postop trajectories: %d (%d patients, %d sides)\n', height(post_ov), ...
    numel(unique(post_ov.Code)), numel(unique(strcat(string(post_ov.Code), string(post_ov.Side)))));

%% 2. Per-contact distances: whole-PLIC (1) + per-segment (10), ALL 8 contacts
% (unlike the orientation angle, distance is defined for ring contacts too)
overview.distWhole = nan(height(overview), 1);
for k = 1:10
    overview.(sprintf('dist_%d', k)) = nan(height(overview), 1);
end

patients = unique(overview.Code(overview.cond == 1), 'stable');
for i = 1:numel(patients)
    p = patients(i);
    recof = fullfile(bids_root, "sub-"+string(p), "reconstruction", ...
                     "sub-"+string(p)+"_desc-reconstruction.mat");
    if ~isfile(recof)
        warning('supp_wpa_distance_to_plic: reconstruction missing for %s', p); continue
    end
    r = load(recof); reco = r.reco;

    rows_p = find(overview.Code == p & overview.cond == 1);
    % Group rows by side so the (expensive-ish) segment load happens once per side.
    for sideTag = ["right", "left"]
        rows_side = rows_p(string(overview.Side(rows_p)) == sideTag);
        if isempty(rows_side), continue; end
        side = 1; if sideTag == "left", side = 2; end
        if isempty(reco.scrf.coords_mm{side}) || size(reco.scrf.coords_mm{side}, 1) < 8
            continue
        end

        segs_native = warp_all_plic_segments_to_native( ...
            fullfile(bids_root, "sub-"+string(p)), plic_dir, char(sideTag));
        wholePts = cat(1, segs_native{:});

        for row = rows_side'
            contactnum = str2double(string(overview.Contact(row)));
            if isnan(contactnum) || contactnum < 1 || contactnum > 8
                continue
            end
            centroid = reco.scrf.coords_mm{side}(contactnum, :);
            overview.distWhole(row) = min(vecnorm(wholePts(:,1:3) - centroid, 2, 2));
            for k = 1:10
                overview.(sprintf('dist_%d', k))(row) = ...
                    min(vecnorm(segs_native{k}(:,1:3) - centroid, 2, 2));
            end
        end
    end
    fprintf('  distances computed: %s (%d/%d patients)\n', p, i, numel(patients));
end

% Broadcast to the flat 14-row-per-trajectory table.
data.distWhole = repelem(overview.distWhole, 14, 1);
distSegCols = arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false);
for k = 1:10
    data.(distSegCols{k}) = repelem(overview.(distSegCols{k}), 14, 1);
end

keepTraj = overview.cond == 1 & ~isnan(overview.distWhole);
fprintf('n trajectories with valid distance: %d / %d postop\n', sum(keepTraj), height(post_ov));

save(fullfile(repoRoot, 'supp_wpa_distance_features.mat'), 'data', 'overview', 'keepTraj');
fprintf('Saved supp_wpa_distance_features.mat (checkpoint before modeling)\n');

%% 3. Model A -- single whole-PLIC distance (WP-A M1), manual LOOCV
% Mirrors supp_wpg_angle_only_model.m's pattern: ClinAny ~ Amplitude*distWhole,
% leave-one-patient-out, sub-bin threshold interpolation + calibration reused
% verbatim from the real pipeline (getinterpresults.m).
keepDataA = repelem(keepTraj, 14, 1);
ovA  = overview(keepTraj, :);
datA = data(keepDataA, :);

% Same random-effects structure as every other rung, so the ablation is a
% fair comparison. Postop-only data, so (1|hemID) rather than (cond|hemID).
fmA = 'ClinAny ~ Amplitude*distWhole + (1|hemID)';
datA.yhat(:) = nan;
ovA.yhat(:)  = nan;

patsA = unique(datA.Code, 'stable');
warning('off', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');
for i = 1:numel(patsA)
    indtest  = datA.Code == patsA(i);
    indtrain = datA.Code ~= patsA(i);
    indtest_ov = ovA.Code == patsA(i);

    test  = datA(indtest, :);
    train = datA(indtrain, :);
    if ~height(test), continue; end

    glme = fitglme(train, fmA, 'link', 'logit', 'distribution', 'Binomial', ...
        'FitMethod', 'Laplace');
    datA.yhat(indtest) = predict(glme, test);
    test.yhat = datA.yhat(indtest);

    threshAmp_hat_raw = getinterpresults(100, glme, test, 0.5);
    train.yhat = predict(glme, train);
    threshAmp_hat_raw_train = getinterpresults(100, glme, train, 0.5);
    threshAmp_train = train.ClinDouble(1:14:end);
    valid = ~isnan(threshAmp_hat_raw_train) & ~isnan(threshAmp_train);
    lmcal = fitlm(threshAmp_hat_raw_train(valid), threshAmp_train(valid));
    ovA.yhat(indtest_ov) = predict(lmcal, threshAmp_hat_raw);
end
warning('on', 'all');

[~, ~, ~, AUC_A] = perfcurve(datA.ClinAny, datA.yhat, 1);
COD_A = getCoD(ovA.yhat, ovA.ClinAny);
MAE_A = nanmean(abs(ovA.yhat - ovA.ClinAny));

fprintf('\n=== Model A: whole-PLIC distance alone (no PAM) -- postop, LOOCV ===\n');
fprintf('AUC : %.3f   [full model: 0.97]\n', AUC_A);
fprintf('COD : %.1f%%  [full model: 35.3%%]\n', COD_A*100);
fprintf('MAE : %.2f mA [full model: 0.59]\n', MAE_A);
res_A = topBottomAccuracy_new(ovA, '1', 1);
disp(res_A(strcmp(res_A.contactMode, 'dir_level'), :));

%% 4. Model B -- 10-segment distance, PCA-compressed (reuses the real pipeline)
% train=0/test=0 avoids definemdlfm's cond* prefix (postop-only data has no
% cond variation to interact with) while keeping applypca/ncomp identical to
% the paper's primary model. wPAM_dist occupies the exact slot wPAM_post
% (diameter-weighted PAM) normally does -- run_looAnalysis is agnostic to
% what that matrix means.
settingsB = settings;
settingsB.mdl.predictor = [{'Amplitude'}, arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false)];
settingsB.train = 0;
settingsB = definemdlfm(setfield(settingsB, 'test', 0)); %#ok<SFLD>

keepDataB = repelem(keepTraj, 14, 1);
d_distB  = data(keepDataB, :);
ov_distB = overview(keepTraj, :);
wPAM_distB = table2array(d_distB(:, distSegCols));

[d_distB, ov_distB, glme_distB, pcainfo_distB] = run_looAnalysis(d_distB, ov_distB, settingsB, wPAM_distB);
[stats_distB, ~, ov_distB] = mdl_stats(d_distB, ov_distB, settingsB);

fprintf('\n=== Model B: 10-segment PLIC distance, PCA-4 (no PAM) -- postop, LOOCV ===\n');
fprintf('AUC : %.3f   [full model: 0.97]\n', stats_distB.AUC);
fprintf('COD : %.1f%%  [full model: 35.3%%]\n', stats_distB.R2*100);
fprintf('MAE : %.2f mA [full model: 0.59]\n', stats_distB.MAE);
res_B = topBottomAccuracy_new(ov_distB, '1', 1);
disp(res_B(strcmp(res_B.contactMode, 'dir_level'), :));

%% 5. Save
save(fullfile(repoRoot, 'supp_wpa_distance_model_results.mat'), ...
    'ovA', 'datA', 'AUC_A', 'COD_A', 'MAE_A', 'res_A', ...
    'ov_distB', 'd_distB', 'stats_distB', 'res_B', 'pcainfo_distB');
fprintf('\nSaved supp_wpa_distance_model_results.mat\n');
