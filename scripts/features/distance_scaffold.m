% distance_scaffold.m
%
% WP-A distance-to-PLIC model, trained on BOTH cohorts (train=2, cond*
% interaction) -- matching the primary manuscript model's actual training
% configuration, evaluated separately on postop (test=0) and intraop
% (test=1). Extends supp_wpa_distance_to_plic.m (which was postop-only).
%
% ── Intraop electrode positions ────────────────────────────────────────
% Intraop electrodes have a SINGLE contact (temporary microelectrode at a
% named trajectory position: Z/PL/PM/AM/AL/L), so unlike postop there is no
% Lead-DBS reconstruction to draw a centroid from. Coordinates instead come
% from C:\Users\jan-r\Dropbox\IC_PAM\Data_Mario\Intraop_Data.xlsx
% (TipX/Y/Z, native mm), keyed on (Code, Side, Label, Depth) -- Label alone
% is NOT a unique key (multiple trajectories can share a depth), so Depth
% must be preserved throughout, unlike loadpamdata.m's shared pipeline
% (which renames Label->Contact and DROPS Depth). This script therefore
% reimplements loadpamdata.m's intraop ClinAny/ClinDouble logic directly
% (verified against that function's source) instead of calling it, so the
% join key survives.
%
% Verified (see project memory): intraop Tip coordinates are in the same
% pre-brainshift-correction space as reco.scrf (~0.6-0.7mm agreement at a
% shared depth for a patient with both) -- consistent with postop's use of
% reco.scrf throughout this analysis.
%
% ── Two warping pipelines ────────────────────────────────────────────────
% 11 of the 42 intraop patients have a modern BIDS reconstruction
% (warp_all_plic_segments_to_native.m). The other 31 only have a classic
% (pre-BIDS) Lead-DBS folder under Imaging\Lokas -- handled by
% warp_all_plic_segments_to_native_classic.m, which uses
% warp_points_classic_ants.m (validated to 0.0001mm against the BIDS path
% on a patient with both folder types).

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
bids_root = data_paths('bids_root');
lokas_root = data_paths('lokas_root');
plic_dir = data_paths('plic_dir');

%% 1. Postop: reload flat/overview scaffolding + distances (mirrors supp_wpa_distance_to_plic.m)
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
fprintf('Loaded combined (loadpamdata): %d flat rows, %d trajectories.\n', height(data), height(overview));

directional_idx = 1:8;  %#ok<NASGU> % unused here (postop distance uses all 8 contacts, see below)
overview.distWhole = nan(height(overview), 1);
distSegCols = arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false);
for k = 1:10
    overview.(distSegCols{k}) = nan(height(overview), 1);
end

postPats = unique(overview.Code(overview.cond == 1), 'stable');
for i = 1:numel(postPats)
    p = postPats(i);
    recof = fullfile(bids_root, "sub-"+string(p), "reconstruction", "sub-"+string(p)+"_desc-reconstruction.mat");
    if ~isfile(recof)
        warning('supp_wpa_distance_to_plic_train2: postop reconstruction missing for %s', p); continue
    end
    r = load(recof); reco = r.reco;

    rows_p = find(overview.Code == p & overview.cond == 1);
    for sideTag = ["right", "left"]
        rows_side = rows_p(string(overview.Side(rows_p)) == sideTag);
        if isempty(rows_side), continue; end
        side = 1; if sideTag == "left", side = 2; end
        if isempty(reco.scrf.coords_mm{side}) || size(reco.scrf.coords_mm{side}, 1) < 8
            continue
        end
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
fprintf('Postop: n trajectories with valid distance: %d / %d\n', ...
    sum(~isnan(overview.distWhole) & overview.cond == 1), sum(overview.cond == 1));

%% 2. Intraop: custom loader (keeps Depth for coordinate join -- see header)
diamProbe = 2;
sRaw = load(fullfile(settings.pth_pamdata, sprintf('IntraOP_PA_CC4_comb_%d.mat', diamProbe)));
IntraRaw = sRaw.PatientsIntraOP_PA(:, {'Code','Side','Label','Depth','Amplitude'});
IntraRaw.cond(:) = 0;

sT = load('PatTable_intraop.mat');
PatTable = sT.PatTable;
threshmat = repmat(PatTable.clin_any, 1, 14)';
refmat    = repmat(0.5:0.5:7, size(threshmat, 2), 1)';
binmat    = double(threshmat <= refmat);
binmat(isnan(threshmat)) = nan;
IntraRaw.ClinAny = binmat(:);

ytmp     = reshape(IntraRaw.ClinAny, 14, []);
ytmpdiff = diff(cat(1, ytmp, zeros(1, size(ytmp, 2))));
[ampind, trajind] = find(ytmpdiff == 1);
threshamp    = ampind * 0.5 + 0.25;
allthreshtmp = nan(1, size(ytmp, 2));
allthreshtmp(trajind) = threshamp;
allthreshtmp = repmat(allthreshtmp, 14, 1);
IntraRaw.ClinDouble = allthreshtmp(:);

indnan = isnan(IntraRaw.ClinAny);
IntraRaw(indnan, :) = [];
fprintf('Intraop (custom loader): %d flat rows, %d trajectories (matches loadpamdata''s filtering).\n', ...
    height(IntraRaw), height(IntraRaw) / 14);

% Stringify Code/Label here (not just Side, which must stay li/re a while
% longer for the Excel join below) so all comparisons in step 3 are
% string-vs-string, not categorical-vs-string (which errors).
IntraRaw.Code  = string(IntraRaw.Code);
IntraRaw.Label = string(IntraRaw.Label);

ovIntra = IntraRaw(1:14:end, {'Code','Side','Label','Depth','cond'});
ovIntra.ClinDouble = IntraRaw.ClinDouble(1:14:end);
ovIntra.hemID = categorical(strcat(string(ovIntra.Code), string(ovIntra.Side)));

%% 3. Join Excel Tip coordinates, compute intraop distances
xlTbl = readtable(data_paths('intraop_xlsx'));
xlTbl.Code = string(xlTbl.Code);
xlTbl.Hemisphere = string(xlTbl.Hemisphere);
xlTbl.Label = string(xlTbl.Label);

ovIntra.distWhole = nan(height(ovIntra), 1);
for k = 1:10
    ovIntra.(distSegCols{k}) = nan(height(ovIntra), 1);
end

bids_root_s = string(bids_root);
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
        if ~useBids && ~useClassic
            continue   % no usable reconstruction for this patient -- rows stay NaN, dropped later
        end

        if useBids
            segs_native = warp_all_plic_segments_to_native(fullfile(bids_root, "sub-"+string(p)), plic_dir, char(sideTag));
        else
            segs_native = warp_all_plic_segments_to_native_classic(lokasPath, plic_dir, char(sideTag));
        end
        wholePts = cat(1, segs_native{:});

        for row = rows_side'
            xlSel = xlTbl.Code == p & xlTbl.Hemisphere == sideTag2 & xlTbl.Label == string(ovIntra.Label(row)) ...
                & abs(xlTbl.Depth - ovIntra.Depth(row)) < 0.01;
            if sum(xlSel) ~= 1
                continue   % no unique coordinate match -- leave NaN
            end
            centroid = [xlTbl.TipX(xlSel), xlTbl.TipY(xlSel), xlTbl.TipZ(xlSel)];
            ovIntra.distWhole(row) = min(vecnorm(wholePts(:,1:3) - centroid, 2, 2));
            for k = 1:10
                ovIntra.(distSegCols{k})(row) = min(vecnorm(segs_native{k}(:,1:3) - centroid, 2, 2));
            end
        end
    end
    fprintf('  intraop distances: %s (%d/%d patients)\n', p, i, numel(intraPats));
end
fprintf('Intraop: n trajectories with valid distance: %d / %d\n', sum(~isnan(ovIntra.distWhole)), height(ovIntra));

save(fullfile(ckDir, 'supp_wpa_distance_train2_features.mat'), 'overview', 'ovIntra', 'IntraRaw', 'distSegCols');
fprintf('Saved supp_wpa_distance_train2_features.mat (checkpoint before modeling)\n');

%% 4. Combine postop + intraop into one dataset (built directly from trusted
% pieces -- NOT from loadpamdata's combined output, whose intraop Contact
% column lost Depth and can't be reliably re-joined to ovIntra's distances).

% Harmonise Side to left/right (loadpamdata's convention) -- done AFTER the
% Excel join above, which needed the raw li/re values to match xlTbl.Hemisphere.
IntraRaw.Side(IntraRaw.Side == "re") = "right";
IntraRaw.Side(IntraRaw.Side == "li") = "left";
ovIntra.Side(ovIntra.Side == "re")   = "right";
ovIntra.Side(ovIntra.Side == "li")   = "left";
ovIntra.hemID = categorical(strcat(string(ovIntra.Code), string(ovIntra.Side)));

% Stringify Code/Side/Contact everywhere so vertcat can't trip over a
% categorical-vs-string/cell mismatch between the two independently-built halves.
IntraRaw.Code = string(IntraRaw.Code); IntraRaw.Side = string(IntraRaw.Side);
ovIntra.Code  = string(ovIntra.Code);  ovIntra.Side  = string(ovIntra.Side);

ovPost  = overview(overview.cond == 1, :);
dataPost = data(data.cond == 1, :);
dataPost.distWhole = repelem(ovPost.distWhole, 14, 1);
for k = 1:10
    dataPost.(distSegCols{k}) = repelem(ovPost.(distSegCols{k}), 14, 1);
end
dataPost.Code    = string(dataPost.Code);
dataPost.Side    = string(dataPost.Side);
dataPost.Contact = string(dataPost.Contact);
ovPost.Code      = string(ovPost.Code);
ovPost.Side      = string(ovPost.Side);
ovPost.Contact   = string(ovPost.Contact);

IntraRaw.distWhole = repelem(ovIntra.distWhole, 14, 1);
for k = 1:10
    IntraRaw.(distSegCols{k}) = repelem(ovIntra.(distSegCols{k}), 14, 1);
end
IntraRaw.Contact = string(IntraRaw.Label);   % kept for column-set parity; not a unique key (see header)
ovIntra.Contact  = string(ovIntra.Label);

commonDataCols = {'Code','Side','Contact','cond','Amplitude','ClinAny','ClinDouble','distWhole', distSegCols{:}}; %#ok<CCAT>
dataComb = [IntraRaw(:, commonDataCols); dataPost(:, commonDataCols)];

% overview.ClinAny convention = continuous threshold (matches loadpamdata,
% which never creates an overview.ClinDouble column -- only the flat table
% has one). ovIntra's ClinDouble IS that continuous threshold; rename to match.
ovIntra.ClinAny = ovIntra.ClinDouble;
commonOvCols = {'Code','Side','Contact','cond','ClinAny','hemID','distWhole', distSegCols{:}}; %#ok<CCAT>
ovComb = [ovIntra(:, commonOvCols); ovPost(:, commonOvCols)];

% Placeholder: run_looAnalysis.m unconditionally fits a secondary
% "intraop threshold -> postop threshold" baseline (overview.introppred),
% which needs overview.intraopthresh (real version requires matching each
% postop trajectory to its chosen intraop counterpart via
% PatOverview_final.mat -- not needed for THIS analysis, which only uses
% the primary GLME's yhat/AUC/COD/MAE). Setting it equal to ClinAny keeps
% fitlm from erroring on missing/degenerate data; the resulting introppred
% baseline column is meaningless and intentionally ignored below.
ovComb.intraopthresh = ovComb.ClinAny;

keepComb = ~isnan(dataComb.distWhole);
for k = 1:10
    keepComb = keepComb & ~isnan(dataComb.(distSegCols{k}));
end
dataComb = dataComb(keepComb, :);
keepOv = ~isnan(ovComb.distWhole);
for k = 1:10
    keepOv = keepOv & ~isnan(ovComb.(distSegCols{k}));
end
ovComb = ovComb(keepOv, :);

fprintf('\nCombined train=2 dataset: %d flat rows (%d postop-cond, %d intraop-cond), %d trajectories.\n', ...
    height(dataComb), sum(dataComb.cond==1), sum(dataComb.cond==0), height(ovComb));

%% 5. Train=2 model B (10-segment distance, PCA-4) -- matches the real model's
% actual training configuration (cond*Amplitude + cond*PCAtract_1..4).
settingsT2 = settings;
settingsT2.mdl.predictor = [{'Amplitude'}, arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false)];
settingsT2.train = 2;

results = struct();
for testCond = [0, 1]
    label = "postop"; if testCond == 1, label = "intraop"; end
    fprintf('\n=== Train=2, test=%d (%s) ===\n', testCond, label);

    sT2 = definemdlfm(setfield(settingsT2, 'test', testCond)); %#ok<SFLD>
    wPAM_distT2 = table2array(dataComb(:, distSegCols));

    [dOut, ovOut, glmeOut, pcaOut] = run_looAnalysis(dataComb, ovComb, sT2, wPAM_distT2); %#ok<ASGLU>
    [statsOut, ~, ovOut] = mdl_stats(dOut, ovOut, sT2);

    fprintf('AUC : %.3f\n', statsOut.AUC);
    fprintf('COD : %.1f%%\n', statsOut.R2 * 100);
    fprintf('MAE : %.2f mA\n', statsOut.MAE);

    results.(label).stats = statsOut;
    results.(label).ov = ovOut;
    if testCond == 0
        % topBottomAccuracy_core only knows how to numeric-convert a
        % categorical Contact column (str2double(string(.))); ours is a
        % plain string throughout this script, so convert just for this call.
        ovOutRank = ovOut;
        ovOutRank.Contact = categorical(ovOutRank.Contact);
        resRankT2 = topBottomAccuracy_new(ovOutRank, '1', 1);
        disp(resRankT2(strcmp(resRankT2.contactMode, 'dir_level'), :));
        results.(label).ranking = resRankT2;
    end
end

save(fullfile(ckDir, 'supp_wpa_distance_train2_model_results.mat'), 'results', 'dataComb', 'ovComb');
fprintf('\nSaved supp_wpa_distance_train2_model_results.mat\n');
