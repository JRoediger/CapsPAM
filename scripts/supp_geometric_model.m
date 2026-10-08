% supp_geometric_model.m
%
% Unified "no biophysics" geometric baseline model -- toggle useDistance /
% useAngle below to run distance-only, angle-only, or combined. Consolidates
% supp_combined_distance_angle_full.m + supp_angle_only_full_masked.m (and
% serves as the manual-LOOCV equivalent of supp_all_models_randomeffects.m's
% run_looAnalysis-based distance-only section, for a consistent
% implementation across all three configurations).
%
% Both cohorts pooled (train=2 semantics: (cond|hemID) random effects,
% cond*Amplitude), all 8 postop contacts. Angle terms are masked to zero
% for rows where angle is undefined (ring contacts, all of intraop) rather
% than dropping those rows -- see the "Why masking, not restriction" note
% below. No cond* on the angle terms: cosA_eff/sinA_eff are already
% identically zero for every cond=0 row by construction, so cond:cosA_eff
% would be collinear with the cosA_eff main effect.
%
% ── Why masking, not restriction ─────────────────────────────────────────
% Angle is geometrically undefined (not just unmeasured) for ring contacts
% (1, 8 -- no facing direction) and intraop (single-contact microelectrodes,
% no rotational orientation). Restricting the whole model to postop
% directional contacts (2-7) throws away 75% of the data for the SHARED
% parameters (Amplitude, distance, cond) too. Instead: hasAngle = 1 only
% where angle is defined; cosA_eff = hasAngle.*cos(angle), sinA_eff =
% hasAngle.*sin(angle) -- exactly 0 elsewhere, so the angle terms
% contribute nothing to those rows' predicted logit (standard "switch"/
% masked-interaction technique for a structurally missing covariate, cf.
% Miettinen 1985), while cond/Amplitude/distance still use the full dataset.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

%% ==================== CONFIGURATION ====================
useDistance = true;
useAngle    = true;
% ==========================================================

if ~useDistance && ~useAngle
    error('supp_geometric_model: at least one of useDistance/useAngle must be true.');
end
configLabel = strjoin([repmat({'distance'}, 1, useDistance), repmat({'angle'}, 1, useAngle)], '+');
fprintf('Configuration: %s\n', configLabel);

DATA_ROOT  = 'F:\IC-PAM\OGER_Analyse\Data';
bids_root  = 'G:\ICPAMv3backup\derivatives\leaddbs';
lokas_root = 'F:\IC-PAM\OGER_Analyse\Data\Imaging\Lokas';
plic_dir   = 'F:\IC-PAM\OGER_Analyse\Data\AysuTract\Sahin_CST\Sahin_CST';
featureCache = fullfile(repoRoot, 'supp_combined_full_masked_features.mat');

%% 1. Load features (both distance and angle always computed/cached, regardless
% of which flags are set -- cheap once the checkpoint or the PLIC native-space
% cache exists, and keeps this a pure config toggle with no recompute).
if isfile(featureCache)
    fprintf('Loading cached features from %s\n', featureCache);
    S = load(featureCache, 'dataComb', 'ovComb', 'distSegCols');
    dataComb = S.dataComb; ovComb = S.ovComb; distSegCols = S.distSegCols;
else
    fprintf('No feature cache found -- computing from scratch (see supp_combined_distance_angle_full.m).\n');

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
    settingsBase.train = 2;
    settingsBase.randomEffects = 'cond|hemID';
    settingsBase.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

    s_post = definemdlfm(setfield(settingsBase, 'test', 0)); %#ok<SFLD>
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

    IntraRaw.Side = string(IntraRaw.Side); ovIntra.Side = string(ovIntra.Side);
    IntraRaw.Side(IntraRaw.Side == "re") = "right"; IntraRaw.Side(IntraRaw.Side == "li") = "left";
    ovIntra.Side(ovIntra.Side == "re")   = "right"; ovIntra.Side(ovIntra.Side == "li")   = "left";
    IntraRaw.hemID = categorical(strcat(IntraRaw.Code, IntraRaw.Side));
    ovIntra.hemID  = categorical(strcat(ovIntra.Code, ovIntra.Side));
    IntraRaw.Code = string(IntraRaw.Code); ovIntra.Code = string(ovIntra.Code);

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

    keepComb = ~isnan(dataComb.distWhole);
    for k = 1:10, keepComb = keepComb & ~isnan(dataComb.(distSegCols{k})); end
    dataComb = dataComb(keepComb, :);
    keepOv = ~isnan(ovComb.distWhole);
    for k = 1:10, keepOv = keepOv & ~isnan(ovComb.(distSegCols{k})); end
    ovComb = ovComb(keepOv, :);

    angleTbl = load(fullfile(repoRoot, 'supp_wpg_orientation_results.mat'), 'post');
    angleTbl = angleTbl.post(:, {'Code','Side','Contact','angle_deg'});
    angleTbl.Code = string(angleTbl.Code); angleTbl.Side = string(angleTbl.Side); angleTbl.Contact = string(angleTbl.Contact);
    angleTbl = angleTbl(~isnan(angleTbl.angle_deg), :);

    keyData  = strcat(dataComb.Code, "_", dataComb.Side, "_", dataComb.Contact);
    keyOv    = strcat(ovComb.Code, "_", ovComb.Side, "_", ovComb.Contact);
    keyAngle = strcat(angleTbl.Code, "_", angleTbl.Side, "_", angleTbl.Contact);

    [tfD, locD] = ismember(keyData, keyAngle);
    dataComb.hasAngle = tfD;
    dataComb.angle_deg = nan(height(dataComb), 1);
    dataComb.angle_deg(tfD) = angleTbl.angle_deg(locD(tfD));
    angle_filled = dataComb.angle_deg; angle_filled(~tfD) = 0;
    dataComb.cosA_eff = dataComb.hasAngle .* cos(deg2rad(angle_filled));
    dataComb.sinA_eff = dataComb.hasAngle .* sin(deg2rad(angle_filled));

    [tfO, ~] = ismember(keyOv, keyAngle);
    ovComb.hasAngle = tfO;

    save(featureCache, 'dataComb', 'ovComb', 'distSegCols');
    fprintf('Saved %s\n', featureCache);
end

fprintf('Dataset: %d flat rows, %d trajectories, %d (%.1f%%) with angle available.\n', ...
    height(dataComb), height(ovComb), sum(dataComb.hasAngle), 100*mean(dataComb.hasAngle));

%% 2. Build formula from the useDistance/useAngle toggles
fmParts = {'cond*Amplitude'};
if useDistance
    fmParts = [fmParts, {'cond*PCAdist_1','cond*PCAdist_2','cond*PCAdist_3','cond*PCAdist_4'}]; %#ok<AGROW>
end
if useAngle
    fmParts = [fmParts, {'Amplitude*cosA_eff','Amplitude*sinA_eff'}]; %#ok<AGROW>
end
fm = ['ClinAny ~ ' strjoin(fmParts, ' + ') ' + (cond|hemID)'];
fprintf('Formula: %s\n', fm);

%% 3. LOOCV, both cohorts pooled for training, evaluated separately (test=0/1)
ncomp = 4;
settingsPCA.ncomp = ncomp;

pats = unique(dataComb.Code, 'stable');
dataComb.yhat = nan(height(dataComb), 1);
ovComb.yhat   = nan(height(ovComb), 1);

warning('off', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');
for i = 1:numel(pats)
    indtrain = dataComb.Code ~= pats(i);
    indtest  = dataComb.Code == pats(i);
    indtest_ov = ovComb.Code == pats(i);
    if ~any(indtest), continue; end

    if useDistance
        distMatAll = table2array(dataComb(:, distSegCols));
        wPAMpca = applypcaonpam(distMatAll, settingsPCA, indtrain);
        for k = 1:ncomp
            dataComb.(sprintf('PCAdist_%d', k)) = wPAMpca(:, k);
        end
    end

    train = dataComb(indtrain, :);
    test  = dataComb(indtest, :);

    glme = fitglme(train, fm, 'link', 'logit', 'distribution', 'Binomial', 'FitMethod', 'Laplace');
    yhat_row = predict(glme, test, 'Conditional', false);
    dataComb.yhat(indtest) = yhat_row;
    test.yhat = yhat_row;

    threshAmp_hat_raw = getinterpresults(100, glme, test, 0.5);
    train.yhat = predict(glme, train, 'Conditional', false);
    threshAmp_hat_raw_train = getinterpresults(100, glme, train, 0.5);
    threshAmp_train = train.ClinDouble(1:14:end);
    validCal = ~isnan(threshAmp_hat_raw_train) & ~isnan(threshAmp_train);
    lmcal = fitlm(threshAmp_hat_raw_train(validCal), threshAmp_train(validCal));
    ovComb.yhat(indtest_ov) = predict(lmcal, threshAmp_hat_raw);
end
warning('on', 'all');

%% 4. Metrics, postop and intraop reported separately
fprintf('\n=== Configuration: %s ===\n', configLabel);
fprintf('%-10s %8s %8s %8s %10s\n', 'Cohort', 'AUC', 'COD', 'MAE', 'dir_level bottom');
resultsGeo = struct('config', configLabel);
for testCond = [0, 1]
    label = "postop"; if testCond == 1, label = "intraop"; end
    dSub = dataComb(dataComb.cond == testCond, :);
    ovSub = ovComb(ovComb.cond == testCond, :);
    [~, ~, ~, auc] = perfcurve(dSub.ClinAny, dSub.yhat, 1);
    cod = getCoD(ovSub.yhat, ovSub.ClinAny);
    mae = nanmean(abs(ovSub.yhat - ovSub.ClinAny));
    fprintf('%-10s %8.3f %7.1f%% %6.2f mA', label, auc, cod*100, mae);
    resultsGeo.(label).stats = struct('AUC', auc, 'COD', cod, 'MAE', mae);
    if testCond == 0
        ovRank = ovComb; ovRank.Contact = categorical(ovRank.Contact);
        resRank = topBottomAccuracy_new(ovRank, '1', 1);
        dl = resRank(strcmp(resRank.contactMode,'dir_level') & strcmp(resRank.mode,'bottom'), :);
        fprintf('   %.1f%% (p=%.3g)', dl.acc_pct, dl.pval);
        resultsGeo.postop.ranking = dl;
    end
    fprintf('\n');
end

outFile = fullfile(repoRoot, sprintf('supp_geometric_model_%s_results.mat', strrep(configLabel, '+', '_')));
save(outFile, 'dataComb', 'ovComb', 'resultsGeo', 'fm');
fprintf('\nSaved %s\n', outFile);
