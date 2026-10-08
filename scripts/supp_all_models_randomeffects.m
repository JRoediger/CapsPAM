% supp_all_models_randomeffects.m
%
% Repeats all four analyses (PAM/full model, distance-only, angle-only,
% combined) with an added (cond|hemID) random-effects term, train=2 where
% that's meaningful, postop and intraop reported separately.
%
% ── Why angle/combined can't fully match this spec ──────────────────────
% Angle has no intraop analogue (single-contact microelectrodes have no
% rotational orientation) and no ring-contact analogue (contacts 1/8 have
% no facing direction -- geometrically undefined, not just unmeasured).
% So for angle-only and combined: no train=2 (intraop rows don't exist for
% this feature), directional contacts (2-7) only, and (1|hemID) instead of
% (cond|hemID) as the random-effects term (no cond variation in
% single-condition data to put a random SLOPE on -- a random intercept per
% electrode is the closest sensible analogue). This is stated explicitly
% in the results, not silently substituted.
%
% PAM and distance both reuse run_looAnalysis.m unchanged (it already
% supports settings.randomEffects='cond|hemID' generically -- FitMethod
% Laplace, Conditional=false prediction for held-out patients' unseen
% hemID groups -- see definemdlfm.m/run_looAnalysis.m headers). Angle and
% combined use a manual LOOCV loop (as in supp_wpg_angle_only_model.m /
% supp_combined_distance_angle.m) extended with the same Laplace/
% Conditional=false handling for the random-intercept case.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

DATA_ROOT  = 'F:\IC-PAM\OGER_Analyse\Data';
bids_root  = 'G:\ICPAMv3backup\derivatives\leaddbs';
lokas_root = 'F:\IC-PAM\OGER_Analyse\Data\Imaging\Lokas';
plic_dir   = 'F:\IC-PAM\OGER_Analyse\Data\AysuTract\Sahin_CST\Sahin_CST';

settingsBase.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settingsBase.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settingsBase.pamdata.CC        = 4;
settingsBase.pamdata.Diam_load = 2:10;
settingsBase.pamdata.Diam_run  = 2:10;
settingsBase.pamdata.interp    = 'linear';
settingsBase.threshintp    = true;
settingsBase.threshcorrect = true;
settingsBase.applypca = true;
settingsBase.ncomp    = 4;
settingsBase.SEtype = {"Kapsel", "(Kapsel)"};
settingsBase.truncate = false;
settingsBase.useemg = false;
settingsBase.n.intra = 5054;
settingsBase.n.post  = 2576;

RE = 'cond|hemID';
results = struct();

%% ============ 1. PAM (full model), (cond|hemID), train=2 ============
fprintf('\n########## 1. PAM model, random effects (%s), train=2 ##########\n', RE);
sPAM = settingsBase;
sPAM.randomEffects = RE;
sPAM.train = 2;
sPAM.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

for testCond = [0, 1]
    label = "postop"; if testCond == 1, label = "intraop"; end
    s = definemdlfm(setfield(sPAM, 'test', testCond)); %#ok<SFLD>
    [d, PAMload, ov] = loadpamdata(s);
    [PAM, s] = interpPAMdata(PAMload, s);
    PAM = reshape(PAM, [], s.pamdata.nrun)';
    wPAM = ApplyDiamWeightPAM(PAM, s);
    [d, ov, glme, pcainfo] = run_looAnalysis(d, ov, s, wPAM); %#ok<ASGLU>
    [stats, ~, ov] = mdl_stats(d, ov, s);
    fprintf('PAM %-8s AUC=%.3f COD=%.1f%% MAE=%.2f mA\n', label, stats.AUC, stats.R2*100, stats.MAE);
    results.pam.(label).stats = stats;
    if testCond == 0
        ovRank = ov; ovRank.Contact = categorical(ovRank.Contact);
        res = topBottomAccuracy_new(ovRank, '1', 1);
        results.pam.postop.ranking = res(strcmp(res.contactMode,'dir_level') & strcmp(res.mode,'bottom'), :);
        fprintf('PAM postop dir_level bottom ranking: %.1f%% (chance %.1f%%, p=%.3g)\n', ...
            results.pam.postop.ranking.acc_pct, results.pam.postop.ranking.chance_pct, results.pam.postop.ranking.pval);
    end
end

save(fullfile(repoRoot, 'supp_all_models_randomeffects_partial.mat'), 'results');
fprintf('\nCheckpoint saved after PAM.\n');

%% ============ 2. Distance-only, (cond|hemID), train=2, ALL 8 postop contacts ============
% Feature computation identical to supp_wpa_distance_to_plic_train2.m --
% fast this time since the native-space PLIC cache (BIDS + classic) is
% already warm for all 53 patients from that earlier run.
fprintf('\n########## 2. Distance-only model, random effects (%s), train=2 ##########\n', RE);

s_post = definemdlfm(setfield(sPAM, 'test', 0)); %#ok<SFLD>
[data, ~, overview] = loadpamdata(s_post);

distSegCols = arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false);
overview.distWhole = nan(height(overview), 1);
for k = 1:10, overview.(distSegCols{k}) = nan(height(overview), 1); end

postPats = unique(overview.Code(overview.cond == 1), 'stable');
for i = 1:numel(postPats)
    p = postPats(i);
    recof = fullfile(bids_root, "sub-"+string(p), "reconstruction", "sub-"+string(p)+"_desc-reconstruction.mat");
    if ~isfile(recof), continue; end
    r = load(recof); reco = r.reco;
    rows_p = find(overview.Code == p & overview.cond == 1);
    for sideTag = ["right", "left"]
        rows_side = rows_p(string(overview.Side(rows_p)) == sideTag);
        if isempty(rows_side), continue; end
        side = 1; if sideTag == "left", side = 2; end
        if isempty(reco.scrf.coords_mm{side}) || size(reco.scrf.coords_mm{side}, 1) < 8, continue; end
        segs_native = warp_all_plic_segments_to_native(fullfile(bids_root, "sub-"+string(p)), plic_dir, char(sideTag));
        wholePts = cat(1, segs_native{:});
        for row = rows_side'
            contactnum = str2double(string(overview.Contact(row)));
            if isnan(contactnum) || contactnum < 1 || contactnum > 8, continue; end
            centroid = reco.scrf.coords_mm{side}(contactnum, :);
            overview.distWhole(row) = min(vecnorm(wholePts(:,1:3) - centroid, 2, 2));
            for k = 1:10
                overview.(distSegCols{k})(row) = min(vecnorm(segs_native{k}(:,1:3) - centroid, 2, 2));
            end
        end
    end
end
fprintf('Postop distances: %d / %d valid.\n', sum(~isnan(overview.distWhole) & overview.cond==1), sum(overview.cond==1));

diamProbe = 2;
sRaw = load(fullfile(settingsBase.pth_pamdata, sprintf('IntraOP_PA_CC4_comb_%d.mat', diamProbe)));
IntraRaw = sRaw.PatientsIntraOP_PA(:, {'Code','Side','Label','Depth','Amplitude'});
IntraRaw.cond(:) = 0;
sT = load('PatTable_intraop.mat'); PatTable = sT.PatTable;
threshmat = repmat(PatTable.clin_any, 1, 14)';
refmat    = repmat(0.5:0.5:7, size(threshmat, 2), 1)';
binmat    = double(threshmat <= refmat); binmat(isnan(threshmat)) = nan;
IntraRaw.ClinAny = binmat(:);
ytmp = reshape(IntraRaw.ClinAny, 14, []);
ytmpdiff = diff(cat(1, ytmp, zeros(1, size(ytmp, 2))));
[ampind, trajind] = find(ytmpdiff == 1);
threshamp = ampind * 0.5 + 0.25;
allthreshtmp = nan(1, size(ytmp, 2)); allthreshtmp(trajind) = threshamp;
allthreshtmp = repmat(allthreshtmp, 14, 1);
IntraRaw.ClinDouble = allthreshtmp(:);
indnan = isnan(IntraRaw.ClinAny);
IntraRaw(indnan, :) = [];

IntraRaw.Code  = string(IntraRaw.Code);
IntraRaw.Label = string(IntraRaw.Label);
ovIntra = IntraRaw(1:14:end, {'Code','Side','Label','Depth','cond'});
ovIntra.ClinDouble = IntraRaw.ClinDouble(1:14:end);

xlTbl = readtable('C:\Users\jan-r\Dropbox\IC_PAM\Data_Mario\Intraop_Data.xlsx');
xlTbl.Code = string(xlTbl.Code); xlTbl.Hemisphere = string(xlTbl.Hemisphere); xlTbl.Label = string(xlTbl.Label);

ovIntra.distWhole = nan(height(ovIntra), 1);
for k = 1:10, ovIntra.(distSegCols{k}) = nan(height(ovIntra), 1); end

intraPats = unique(ovIntra.Code, 'stable');
for i = 1:numel(intraPats)
    p = intraPats(i);
    for sideTag2 = ["li", "re"]
        rows_side = find(ovIntra.Code == p & ovIntra.Side == sideTag2);
        if isempty(rows_side), continue; end
        sideTag = "left"; if sideTag2 == "re", sideTag = "right"; end
        bidsRecoFile = fullfile(bids_root, "sub-"+string(p), "reconstruction", "sub-"+string(p)+"_desc-reconstruction.mat");
        lokasPath    = fullfile(lokas_root, string(p));
        useBids = isfile(bidsRecoFile);
        useClassic = ~useBids && isfile(fullfile(lokasPath, 'ea_reconstruction.mat'));
        if ~useBids && ~useClassic, continue; end
        if useBids
            segs_native = warp_all_plic_segments_to_native(fullfile(bids_root, "sub-"+string(p)), plic_dir, char(sideTag));
        else
            segs_native = warp_all_plic_segments_to_native_classic(lokasPath, plic_dir, char(sideTag));
        end
        wholePts = cat(1, segs_native{:});
        for row = rows_side'
            xlSel = xlTbl.Code == p & xlTbl.Hemisphere == sideTag2 & xlTbl.Label == string(ovIntra.Label(row)) ...
                & abs(xlTbl.Depth - ovIntra.Depth(row)) < 0.01;
            if sum(xlSel) ~= 1, continue; end
            centroid = [xlTbl.TipX(xlSel), xlTbl.TipY(xlSel), xlTbl.TipZ(xlSel)];
            ovIntra.distWhole(row) = min(vecnorm(wholePts(:,1:3) - centroid, 2, 2));
            for k = 1:10
                ovIntra.(distSegCols{k})(row) = min(vecnorm(segs_native{k}(:,1:3) - centroid, 2, 2));
            end
        end
    end
end
fprintf('Intraop distances: %d / %d valid.\n', sum(~isnan(ovIntra.distWhole)), height(ovIntra));

IntraRaw.Side(IntraRaw.Side == "re") = "right"; IntraRaw.Side(IntraRaw.Side == "li") = "left";
ovIntra.Side(ovIntra.Side == "re")   = "right"; ovIntra.Side(ovIntra.Side == "li")   = "left";
ovIntra.hemID = categorical(strcat(string(ovIntra.Code), string(ovIntra.Side)));
IntraRaw.Code = string(IntraRaw.Code); ovIntra.Code = string(ovIntra.Code);
IntraRaw.Side = string(IntraRaw.Side); ovIntra.Side = string(ovIntra.Side);
IntraRaw.hemID = categorical(strcat(IntraRaw.Code, IntraRaw.Side));   % needed for (cond|hemID) at the flat-row level

ovPost   = overview(overview.cond == 1, :);
dataPost = data(data.cond == 1, :);
dataPost.distWhole = repelem(ovPost.distWhole, 14, 1);
for k = 1:10, dataPost.(distSegCols{k}) = repelem(ovPost.(distSegCols{k}), 14, 1); end
dataPost.Code = string(dataPost.Code); dataPost.Side = string(dataPost.Side); dataPost.Contact = string(dataPost.Contact);
ovPost.Code = string(ovPost.Code); ovPost.Side = string(ovPost.Side); ovPost.Contact = string(ovPost.Contact);

IntraRaw.distWhole = repelem(ovIntra.distWhole, 14, 1);
for k = 1:10, IntraRaw.(distSegCols{k}) = repelem(ovIntra.(distSegCols{k}), 14, 1); end
IntraRaw.Contact = string(IntraRaw.Label);
ovIntra.Contact  = string(ovIntra.Label);

commonDataCols = {'Code','Side','Contact','cond','Amplitude','ClinAny','ClinDouble','hemID','distWhole', distSegCols{:}}; %#ok<CCAT>
dataComb = [IntraRaw(:, commonDataCols); dataPost(:, commonDataCols)];

ovIntra.ClinAny = ovIntra.ClinDouble;
commonOvCols = {'Code','Side','Contact','cond','ClinAny','hemID','distWhole', distSegCols{:}}; %#ok<CCAT>
ovComb = [ovIntra(:, commonOvCols); ovPost(:, commonOvCols)];
ovComb.intraopthresh = ovComb.ClinAny;   % placeholder -- see supp_wpa_distance_to_plic_train2.m header

keepComb = ~isnan(dataComb.distWhole);
for k = 1:10, keepComb = keepComb & ~isnan(dataComb.(distSegCols{k})); end
dataComb = dataComb(keepComb, :);
keepOv = ~isnan(ovComb.distWhole);
for k = 1:10, keepOv = keepOv & ~isnan(ovComb.(distSegCols{k})); end
ovComb = ovComb(keepOv, :);
fprintf('Combined distance dataset: %d flat rows, %d trajectories.\n', height(dataComb), height(ovComb));

sDist = settingsBase;
sDist.mdl.predictor = [{'Amplitude'}, arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false)];
sDist.randomEffects = RE;
sDist.train = 2;

for testCond = [0, 1]
    label = "postop"; if testCond == 1, label = "intraop"; end
    s = definemdlfm(setfield(sDist, 'test', testCond)); %#ok<SFLD>
    wPAM_dist = table2array(dataComb(:, distSegCols));
    [dOut, ovOut, glmeOut, pcaOut] = run_looAnalysis(dataComb, ovComb, s, wPAM_dist); %#ok<ASGLU>
    [stats, ~, ovOut] = mdl_stats(dOut, ovOut, s);
    fprintf('Distance %-8s AUC=%.3f COD=%.1f%% MAE=%.2f mA\n', label, stats.AUC, stats.R2*100, stats.MAE);
    results.dist.(label).stats = stats;
    if testCond == 0
        ovRank = ovOut; ovRank.Contact = categorical(ovRank.Contact);
        res = topBottomAccuracy_new(ovRank, '1', 1);
        results.dist.postop.ranking = res(strcmp(res.contactMode,'dir_level') & strcmp(res.mode,'bottom'), :);
        fprintf('Distance postop dir_level bottom ranking: %.1f%% (chance %.1f%%, p=%.3g)\n', ...
            results.dist.postop.ranking.acc_pct, results.dist.postop.ranking.chance_pct, results.dist.postop.ranking.pval);
    end
end

save(fullfile(repoRoot, 'supp_all_models_randomeffects_partial.mat'), 'results');
fprintf('\nCheckpoint saved after distance model.\n');

%% ============ 3 & 4. Angle-only and Combined, (1|hemID), postop/directional-only ============
% Reuses the already-joined dat/ov from supp_combined_distance_angle.m
% (postop, directional contacts 2-7, both distance and angle valid) --
% no train=2 possible here (angle undefined for intraop and ring contacts).
fprintf('\n########## 3/4. Angle-only and Combined, random effects (1|hemID), postop/directional only ##########\n');
S34 = load(fullfile(repoRoot, 'supp_combined_distance_angle_results.mat'), 'dat', 'ov');
dat34 = S34.dat(:, {'Code','Side','Contact','cond','Amplitude','ClinAny','ClinDouble','hemID','distWhole', distSegCols{:}, 'angle_deg','cosA','sinA'}); %#ok<CCAT>
ov34  = S34.ov(:, {'Code','Side','Contact','cond','hemID','ClinAny'});

ncomp = 4;
settingsPCA.ncomp = ncomp;

models34 = struct('name', {'angle','comb'}, ...
    'fm', {'ClinAny ~ Amplitude*cosA + Amplitude*sinA + (1|hemID)', ...
           'ClinAny ~ Amplitude*PCAdist_1+Amplitude*PCAdist_2+Amplitude*PCAdist_3+Amplitude*PCAdist_4+Amplitude*cosA+Amplitude*sinA + (1|hemID)'});

for m = 1:numel(models34)
    dat34.(['yhat_' models34(m).name]) = nan(height(dat34), 1);
    ov34.(['yhat_' models34(m).name])  = nan(height(ov34), 1);
end

pats34 = unique(dat34.Code, 'stable');
warning('off', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');
for i = 1:numel(pats34)
    indtest  = dat34.Code == pats34(i);
    indtrain = dat34.Code ~= pats34(i);
    indtest_ov = ov34.Code == pats34(i);
    if ~any(indtest), continue; end

    distMatAll = table2array(dat34(:, distSegCols));
    wPAMpca = applypcaonpam(distMatAll, settingsPCA, indtrain);
    for k = 1:ncomp
        dat34.(sprintf('PCAdist_%d', k)) = wPAMpca(:, k);
    end

    for m = 1:numel(models34)
        [yhat_row, yhat_traj] = fit_predict_fold_re(dat34(indtrain,:), dat34(indtest,:), models34(m).fm);
        dat34.(['yhat_' models34(m).name])(indtest) = yhat_row;
        ov34.(['yhat_' models34(m).name])(indtest_ov) = yhat_traj;
    end
end
warning('on', 'all');

for m = 1:numel(models34)
    yh_row  = dat34.(['yhat_' models34(m).name]);
    yh_traj = ov34.(['yhat_' models34(m).name]);
    [~, ~, ~, auc] = perfcurve(dat34.ClinAny, yh_row, 1);
    cod = getCoD(yh_traj, ov34.ClinAny);
    mae = nanmean(abs(yh_traj - ov34.ClinAny));

    ovRank = ov34; ovRank.yhat = yh_traj; ovRank.Contact = categorical(ovRank.Contact);
    resRank = topBottomAccuracy_new(ovRank, '1', 1);
    dl = resRank(strcmp(resRank.contactMode,'dir_level') & strcmp(resRank.mode,'bottom'), :);

    fprintf('%-8s (postop, 2-7 only) AUC=%.3f COD=%.1f%% MAE=%.2f mA  dir_level bottom=%.1f%% (chance %.1f%%, p=%.3g)\n', ...
        models34(m).name, auc, cod*100, mae, dl.acc_pct, dl.chance_pct, dl.pval);
    results.(models34(m).name).postop.stats = struct('AUC', auc, 'R2', cod, 'MAE', mae);
    results.(models34(m).name).postop.ranking = dl;
end

save(fullfile(repoRoot, 'supp_all_models_randomeffects_results.mat'), 'results');
fprintf('\nSaved supp_all_models_randomeffects_results.mat\n');

%% ---- local helper: fit one fold WITH random effects, return predictions ----
function [yhat_row, yhat_traj] = fit_predict_fold_re(train, test, fm)
glme = fitglme(train, fm, 'link', 'logit', 'distribution', 'Binomial', 'FitMethod', 'Laplace');
yhat_row = predict(glme, test, 'Conditional', false);
test.yhat = yhat_row;

threshAmp_hat_raw = getinterpresults(100, glme, test, 0.5);

train.yhat = predict(glme, train, 'Conditional', false);
threshAmp_hat_raw_train = getinterpresults(100, glme, train, 0.5);
threshAmp_train = train.ClinDouble(1:14:end);
valid = ~isnan(threshAmp_hat_raw_train) & ~isnan(threshAmp_train);
lmcal = fitlm(threshAmp_hat_raw_train(valid), threshAmp_train(valid));
yhat_traj = predict(lmcal, threshAmp_hat_raw);
end
